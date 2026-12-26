# XVII. Upper bound at the same scale

**Proved.** The use of a correlation on a growing torus below is related to the two-direction volume comparison in [C3, Theorem 8.4]. Here we only require finite-dimensional inequalities and limits thereof. The quantum transfer in space need not be a nonnegative kernel.

Use \(X,T,r,C(n,T;r)\) as in XVI. For a ground vector \(\Omega_n\) of unit norm write
\[
 C_0(n;r)=\langle X\Omega_n,e^{-r(H_n-E_0(n))}X\Omega_n\rangle .
\]
By XII the ground state is a unique singlet, hence \(\langle X\rangle=0\). As \(\|X\|\le1\), for \(0<r\le T/2\)
\[
 \begin{split}
  0\le C_0(n;2r)&\le e^{-r\gamma_n}C_0(n;r),\\
  |C_0(n;r)-C(n,T;r)|&\le 2(\exp p(n,T/2)-1).                \tag{XVII.1}
 \end{split}
\]
For the second inequality normalize the exponentials by the ground energies and insert the ground projector in the longer time arc. The remainder has trace norm at most \(s_{T/2}(n)\) of XII, and \(X e^{-r(H-E_0)} X\) has norm at most one. The denominator in the normalized expression is \(1+s_T(n)\). The first inequality is the direct spectral expansion.

Here is a spatial estimate for the **same two insertions**. For \(n\) a multiple of four, \(n\ge8\) and \(q(n/2,T)\le1/4\), we have
\[
 |C(n,T;r)-C(2n,T;r)|\le16 q(n/2,T).                         \tag{XVII.2}
\]
Use the real symmetric matrices \(T_J\) of XII at time \(T\). In the one-site trace defining a single matrix insert \(X\) at the beginning and after \(\lfloor rJ/T\rfloor\) slots, producing \(B_J\). It is again real symmetric since the two signs of \(X\) under time reversal cancel. At every fixed even length \(m\), the same matching expansion, using the powers on the two arcs separately, gives
\[
 \begin{split}
 \frac{\operatorname{tr}(B_J T_J^{m-1})}{\operatorname{tr}T_J^m}
       &\longrightarrow C(m,T;r),\\
 \operatorname{tr} B_J^m &\longrightarrow
 \operatorname{Tr}\big(X_{\rm all} e^{-rH_m}X_{\rm all} e^{-(T-r)H_m}\big)
                              \le Z(m,T),
 \end{split}
\]
where \(X_{\rm all}\) is the tensor product of the one-site operators. Indeed in an eigenbasis the weights at indices \(i,j\) are at most
\((r/T)e^{-T E_i}+(1-r/T)e^{-T E_j}\)
by convexity, and the rows and columns of the insertion have squared norms at most one.

Put \(W_J=\|T_J\|\), take one eigenvector \(v_J\) with eigenvalue \(\lambda_J\) of modulus \(W_J\), and use the spatial \(q_J\) and deleted sum \(s_{J,m}\) as in XII. Even powers give
\[
  (\|B_J\|/W_J)^n\le
       (\operatorname{tr} B_J^n/\operatorname{tr} T_J^n)
                     (1+s_{J,n}).
\]
The limsup of the ratio of norms is thus at most \(\exp(q(n/2,T)/n)<2\), since \(s_{J,n}\le s_{J,n/2}\le e^{q_J(n/2,T)}-1\). For \(m=n,2n\), after division by \(W_J^m\) all terms in the numerator except the contribution of \(v_J\) have total absolute value at most \((\|B_J\|/W_J)s_{J,n/2}\), by \(m-1\ge n/2\). The denominator correction costs at most the same amount. Thus both ratios are within \(2(\|B_J\|/W_J)s_{J,n/2}\) of \(\langle v_J,B_J v_J\rangle/\lambda_J\). This argument allows a negative maximal-modulus eigenvalue. Comparing the two and sending \(J\) to infinity proves (XVII.2).

Set \(n_k=2^k m L^N,\ T_k=M\tau n_k/S\). By (XII.3), at \(k\ge1\) we have
\[
 \begin{split}
 p(n_k,T_k/2)&\le D(n_{k-1},T_{k-1}),\\
 q(n_k/2,2T_k)&\le3D(n_{k-1},T_{k-1})
                   \le(3/64)2^{-2^{k-1}} .
 \end{split}
\]
This uses the \(q(n,4t)\) estimate of XII.2. Compare \((n_k,T_k)\) to \((n_k,2T_k)\) by (XVII.1) twice, then to \((2n_k,2T_k)\) by (XVII.2). In the first comparison \(s_{T_k}(n_k)\le s_{T_k/2}(n_k)\) suffices for the second error. We obtain for \(a=1,2,\ k'\ge k\ge1\)
\[
 |C_0(n_{k'};a r_*)-C(n_k,T_k;a r_*)|
                                     \le C 2^{-2^{k-1}} .     \tag{XVII.3}
\]
Indeed \(2r_*<T_0/2\), so all estimates are applicable and the error series is bounded by a constant times its first term. No cylinder state is needed.

Choose \(k\) least with \(2^k\ge16(1+N)\). This lies in the size range of (XVI.1), and the right side of (XVII.3) is \(o(e^{-2N})\). Hence for all large \(S\) and all \(k'\ge k\),
\[
 C_0(n_{k'};2r_*)\ge \tfrac15 |c_*|^2,\qquad
 C_0(n_{k'};r_*)\le \tfrac12 |c_*|^2 .
\]
We used that the correlations are nonnegative and the modulus of the leading bracket in (XVI.1) lies in \([1/4,5/12]\). It follows from (XVII.1) that
\[
              \gamma_{n_{k'}}(S)\le\log(5/2)/r_* .
\]
For a fixed sufficiently large integer \(S\) these lengths tend to infinity. Therefore (XII.6), with the conversion of length there, gives constants \(0<c<C<\infty\) independent of \(S\) with
\[
              c S^2 e^{-\pi S}\ \le\ \Delta(S)\
                                   \le C S^2 e^{-\pi S}.      \tag{XVII.4}
\]
In particular the upper estimate uses the liminf definition exactly as stated. It is the *lower* estimate which has to control all large even lengths.

