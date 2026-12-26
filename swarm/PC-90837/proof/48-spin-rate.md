# XLVIII. The spin correlation realizes the transfer rate

**Proved.** At fixed spin, for every fixed \(T>0\) the thermal state of XLI on the line satisfies
\[
 \log |\langle S^z_0 S^z_d\rangle_T|=-m(T)d+O_{S,T}(\log(2+d))
                        \quad(d\to\infty).                     \tag{XLVIII.1}
\]
At \(\Delta>0\) the ground expectations on even rings converge on local observables. Write \(\langle\cdot\rangle_\infty\) for their limit. Then
\[
\begin{split}
 \log c_{n,\infty}(d)&=-\mu d+O_S(\log n)
               &&(1\le d\le n/2,\quad n\to\infty\text{ even}),\\
 \log |\langle S^z_0 S^z_d\rangle_\infty|
       &=-\mu d+O_S(\log(2+d))
               &&(d\to\infty).                                \tag{XLVIII.2}
\end{split}
\]
Here \(m,\mu\) are as in XLIII and \(c\) at finite size is as in XLVII. No uniqueness claim for arbitrary ground states on the infinite chain is used or made.

## XLVIII.1 A matrix element at polynomial resolution

Take \(R=n,\ J=n^{12}\) in XLVII. We treat two cases together. In the first \(T>0\) is fixed. In the second \(\Delta>0,\ T=Cn\) for any sufficiently large fixed \(C\). All constants in the proof can depend on the fixed parameters.

There is an even \(l>4,\ l=O(\log n)\), such that \(q(l,T)\le1/10\) for large \(n\). At fixed \(T\) use XLI.1, taking \(l\) constant. In the second case take a seed as in XLIII.3 and \(l=ua\) as there, with dyadic time scale comparable to \(T/t_0\). By the first argument after (XLIII.5), \(q(ua,T)=o(1)\). This latter construction works also at \(T=2n^2\) when \(\Delta>0\). In the notation of XLI.2 for the normalized eigenvalue sums, XLVII.1 at \(l\) and \(2l\) gives
\[
     s_l\le 1/4,\qquad s_l^J\le 1/4 .
\]
Indeed \(q^J=2\log Z^J(l,T;0)-\log Z^J(2l,T;0)=q+O(n^{-4})\) and \(1+s_l^J\le e^{q^J}\) for the square roots of the checkerboard eigenvalues, exactly as for the limiting list. Each sum decreases in the exponent.

The Fourier coefficient \(c_1(n,T)\) is at least \(e^{-nm(T)}/(1+s_n)\) by XLI.1–2. Since \(m(T)\) stays bounded by XLIII, XLVII.1 gives for large \(n\), with \(\rho_J\) the **per-site** second to first ratio for \(K\),
\[
       \tfrac12 e^{-nm(T)}\le c_1^J(n,T)
                    \le s_n^J\le \rho_J^{n-l}s_l^J .
\]
The middle inequality uses the charge of the simple top vector. It follows that
\[
                   -\log\rho_J\le m(T)+O(\log n/n).           \tag{XLVIII.3}
\]
Only this direction of comparison of the two ratios is necessary.

Let \(m_b=2bJ\) be the bit count. Write \(v_0,v_1\) for the normalized positive top vectors of \(K\) in the central slice and one above. As in XXVIII.1, there is at least one \(i\) with
\[
                       v_1^T X_i v_0\ge 1/m_b .
\]
For detail, in the generating polynomials for occupied bits, \(v_1+s v_0\) is stable. Start from a pair of nested monomials \(z^{A+i}+s z^A\), apply powers of \(K\) using XXVI, and rescale \(s\) and the whole polynomial by positive constants at each power so both slices have Euclidean norm one. The two vectors converge, since both initial projections are positive and all eigenvalues are nonnegative with the respective maxima simple (XLI.1). Apply (XXVIII.2) and the summation immediately after it, which only needs stability and normalization. This yields \(1\le m_b\sum_i(v_1^T X_i v_0)^2\).

For even \(d\) between \(2\) and \(n/2\), retain these two vectors in the spectral expansion of
\[
 \frac{\operatorname{tr}(X_i^T K^{d/2}X_i K^{(n-d)/2})}{Z^J}
       \ge \frac{\rho_J^d}{m_b^2(1+s_n^J)} .
\]
Every term is nonnegative by the squares of matrix elements and the spectrum of \(K\). This is exactly the left side of (XLVII.2) with \(a=n-d\). Reflection of the separation and (XLVII.4) give for all \(1\le d\le n/2\),
\[
                         c_{n,T}(d)\ge n^{-C_1} e^{-d m(T)}.  \tag{XLVIII.4}
\]
Here one can first choose an even separation within one of \(d\) and then change by at most two single steps, never through the origin. The errors \(n^{O(1)}e^{-n^3}\) can be absorbed by (XLVIII.3). The polynomial bound on \(m_b\) is essential in this argument.

## XLVIII.2 Returning to the matching construction

By XLI.3–4, for a block operator \(O\) of length \(k\) with \(n-k\ge l\),
\[
 |\langle O\rangle_{n,T}-\langle O\rangle_T|
      \le 2\|O\|\,e^{-(n-k-l)m(T)} .                          \tag{XLVIII.5}
\]
In fact the error from replacing the complementary history power by the top projection is bounded after division by the leading power by \(\|O\|s_{n-k}\). The normalization costs at most \(\|O\|s_n\). The absolute sums converge for every exponent \(>4\), including odd ones, by the uniform tail estimate of XLI.2. Here the matching subdivision tends to infinity with \(n,T,k\) fixed, independently of \(J\) above.

Use \(O=S^z_0 S^z_d,\ k=d+1\). Its line expectation has modulus at most \(S^2 e^{-(d-1)m(T)}\) by (XLI.2) and rotation invariance. Since \(l=O(\log n)\), (XLVIII.5) gives the upper companion of (XLVIII.4), with the polynomial factor now multiplying rather than dividing. At fixed \(T\), taking \(n=4d\) makes (XLVIII.5) exponentially smaller than (XLVIII.4), proving (XLVIII.1).

For \(\Delta>0\), use \(T=C n\) and the same \(T\) on any even size \(n'\in[n,2n]\). For sufficiently large \(n\) the excited sum after factoring out the leading weight is at most
\[
              (2S+1)^{2n}e^{-T\Delta/2}\le e^{-4(1+\mu)n}
\]
by increasing \(C\) once. Thus ground expectations differ from thermal ones by at most twice this last bound times \(\|O\|\). As \(m(T)=\mu+O_S((\log T)/T)\), (XLVIII.4) and its upper companion prove the ring assertion in (XLVIII.2).

On a common block of length \(k\le n/2\) the difference of the two ground expectations is bounded by \(\|O\| n^{C_2}e^{-(n-k)\mu}\) using (XLVIII.5) twice. Compare successively at \(n,2n,4n,\ldots\) and use one last pair of comparable sizes to reach any larger even ring. The geometric tail gives convergence with the same error bound up to a constant. At \(n=4d,\ k=d+1\) this proves the line assertion in (XLVIII.2).

**Numerical.** `diagnostics/current_rate.py` tests the charge-one matrix elements, marked traces, and eigenvalue sum inequalities. See also `dual_checks.py` for the block insertions and `relative.py` for the word comparison.

