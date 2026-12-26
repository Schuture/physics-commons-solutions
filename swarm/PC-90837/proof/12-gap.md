# XII. From one rectangle to the full spectral gap

**Proved.** We give the transfer argument for the exact quantum trace. The proof uses the method of the spin-one and spin-two papers. The simultaneous doubling estimate follows [C3, Lemma 8.2 and Proposition 8.3], with a slightly different threshold. The spatial construction is a finite matching expansion related to [T, Lemma 2.1 and §§3.3–3.4, Appendix C.1]. It works unchanged for both spin parities.

## XII.1 Two moment representations

For even \(n\ge4\) and \(t>0\) in this section write
\[
 Z(n,t)=\operatorname{Tr}e^{-t H_n},\qquad F(n,t)=\log Z(n,t).
\]
Here \(n\) is a spatial circumference and \(t\) is inverse temperature. Define
\[
 p(n,t)=2F(n,t)-F(n,2t),\quad q(n,t)=2F(n,t)-F(2n,t),\quad
 D(n,t)=4F(n,t)-F(2n,2t).
\]
For the time variable we have the exact power sum of \(e^{-E_i(n)}\) to exponent \(t\).

For the spatial variable use the following finite matrices. A bond history is a word of length \(J\) on the alphabet \(0,1,2,3\). At each time slot zero means unused and a number \(a\ne0\) inserts \(X_a=iS^a\) on both ends of that bond, in order \(a=x,y,z\). Set \(X_0=1\). For two histories \(u,v\) put \(T_J(u,v)=0\) if both words use any one slot, and otherwise put
\[
 T_J(u,v)=(t/J)^{(|u|+|v|)/2}
       \operatorname{tr}\prod_{a=1}^J X_{u_a+v_a},
\]
where \(|u|\) counts uses. These matrices are symmetric. They are real, since in the usual \(S^z\) basis complex conjugation followed by a spin rotation through \(\pi\) about \(y\) is antiunitary and fixes each \(iS^a\). Indeed conjugation changes the sign of \(S^y\), and this rotation changes those of \(S^x,S^z\), so the product reverses all three spins as well as \(i\). Conjugating a matrix by the antiunitary complex-conjugates its trace.

Expanding \(\operatorname{tr}(T_J^n)\) in the words at the bonds, each slot chooses a matching \(B\) of the ring, including the empty one. Summing the colors at each used bond independently gives
\[
 \operatorname{tr} T_J^n=\operatorname{Tr}
 \left(\sum_{B\ \mathrm{matching}}\prod_{xy\in B}
                     (-t/J)\,\mathbf S_x\cdot\mathbf S_y\right)^J .
\]
There is no ordering issue within a matching. For fixed \(n,t\) the parenthesis is \(1-tH_n/J+O_{n,t}(J^{-2})\) in matrix norm. Comparing its \(J\)-th power with that of \(e^{-tH_n/J}\) by telescoping, the norm error is \(O_{n,t}(J^{-1})\). Thus
\[
 Z(n,t)=\lim_{J\to\infty}\sum_i |\lambda_{J,i}(t)|^n,          \tag{XII.1}
\]
where the \(\lambda\)'s are the real eigenvalues of \(T_J\). The same matrix is used at all spatial lengths for a given \(t,J\). Evenness of \(n\) is used in (XII.1). The limit is used only for inequalities involving finitely many lengths at a time.

For any nonzero finite nonnegative list \(w\), write \(Z_a=\sum w_i^a\), \(W=\max w_i\) and \(d_a=2\log Z_a-\log Z_{2a}\) for \(a>0\). With \(s_a=Z_a/W^a-1\),
\[
 0\le \log(1+s_a)\le d_a,\qquad s_{2a}\le s_a^2,\qquad
 d_{2a}\le 2(e^{d_a}-1)^2 .
\]
In fact the sum of squares of the probabilities \(w_i^a/Z_a\) is at most their maximum, proving the first inequality, and deleting one maximal entry gives the second. Cancellation of \(W\) proves the third. At \(0\le d_a\le1/4\) the last bound is at most \(4d_a^2\) and \(s_a\le 2d_a\). These apply to \(p\) in time, and to \(q\) in space by taking the limit in the finite-matrix inequalities. For the endpoint \(1/4\) one can use the continuous exponential bound before specializing. The finite-matrix power sums are positive since the empty-empty entry is nonzero. In particular
\[
                 D(n,t)=2p(n,t)+q(n,2t)=2q(n,t)+p(2n,t)\ge0 .
                                                               \tag{XII.2}
\]

## XII.2 Doubling and interpolation

If \(D=D(n,t)\le1/200\), (XII.2) gives \(q(n,2t),p(2n,t)\le D\) and \(p(2n,2t)\le4D^2\). Direct substitution gives
\[
 q(n,4t)=2q(n,2t)-2p(n,2t)+p(2n,2t)\le 2D+4D^2\le3D .
\]
Therefore \(q(2n,4t)\le36D^2\), whence
\[
 D(2n,2t)\le44 D^2\le 64 D^2 .
\]
The threshold is preserved, and iteration yields
\[
                    D(2^k n,2^k t)\le 2^{-2^k}/64 .          \tag{XII.3}
\]
Here \(64/200<1/2\).

For an even \(m\) with \(n\le m\le2n\), use the finite spatial sums and denote their logarithms by \(F_J\). At each temperature write
\[
 F_J(m,t)=m\log W_J(t)+r_J(m,t),
 \qquad 0\le r_J(m,t)\le r_J(n,t)\le q_J(n,t)
\]
where \(W_J(t)=\max_i|\lambda_{J,i}(t)|\), and \(p_J,q_J\) are defined from \(F_J\). The middle inequality follows by summing powers of numbers in \([0,1]\). Eliminating the two linear terms at temperatures \(t,2t\) gives
\[
 p_J(m,t)\le (m/n)\big(p_J(n,t)+q_J(n,2t)\big)+2 q_J(n,t).
\]
Now take the limit at the displayed lengths. By (XII.2) the right side is at most \(4D(n,t)\). This proves the needed interpolation without a thermodynamic limit. In particular, for any even \(m\ge n\), choose \(k\) with \(2^k n\le m<2^{k+1} n\), and apply it at \(2^k t\). The temporal sum on this ring satisfies
\[
 e^{-2^k t\,\gamma_m(S)}
 \le s_{2^k t}(m)\le 2p(m,2^k t)
 \le 8D(2^k n,2^k t)\le 2^{-2^k}/8 .
\]
Here \(s\) deletes only **one** copy of the maximal Boltzmann weight and includes every other eigenstate. We have proved
\[
            D(n,t)\le1/200\quad\Longrightarrow\quad
             \inf_{m\ {\rm even},\ m\ge n}\gamma_m(S)
                    \ge (\log 2)/t .                          \tag{XII.4}
\]
This conclusion contains no symmetry-sector restriction.

For completeness, all shorter even rings have strictly positive gaps individually. In the \(S^z\) product basis multiply the vector with labels \(m_x\) by \(\prod_{x\ {\rm even}}(-1)^{S-m_x}\). In total magnetization zero the off-diagonal elements are nonpositive, with strictly negative entries precisely on allowed transfers of one unit between neighbors. This graph is connected. Write \(m_x+S\) as occupancy with capacity \(2S\). On a path obtained by opening the ring, fill sites from the left up to capacity or until no units remain, bringing the nearest available unit on the right through the intervening vacancies. These moves lead to a common packed configuration. The lowest eigenvector on the graph is unique and strictly positive in this sign convention. Indeed taking componentwise absolute values cannot raise the Rayleigh quotient. Any nonnegative ground vector must be positive by the eigenvector equation and connectivity. Two independent real lowest vectors would give a nonzero vector vanishing at one coordinate and hence such a nonnegative vector with a zero by taking absolute values, a contradiction.

Pair sites into disjoint even-odd neighbors. The product of singlets, with each pair proportional to \(\sum_m (-1)^{S-m}|m,-m\rangle\) in even-odd order, is nonnegative and nonzero in the transformed basis. The pair is a singlet by the raising and lowering matrix elements in I. The unique lowest zero-sector vector has nonzero overlap with this product. Since the zero-sector vector is an eigenvector of total spin squared by commutation and simplicity, it too is a singlet. Every total-spin multiplet present on an even ring has integer spin and a zero-magnetization member, by the ladder decomposition of the global spin generators. Hence this singlet is the unique full ground state. The ladder decomposition follows by taking a highest-weight vector, successively lowering it with squared coefficients \((j+m)(j-m+1)\) for highest weight \(j\), and repeating on its invariant orthogonal complement. The possible weights are integers here. In particular \(\gamma_m>0\) on every fixed even ring. At \(m=4\) the Hamiltonian is \((\mathbf S_1+\mathbf S_3)\cdot(\mathbf S_2+\mathbf S_4)\). For sublattice spins \(a,b\le2S\) and total spin \(j\), its eigenvalue is
\([j(j+1)-a(a+1)-b(b+1)]/2\).
Both sublattices can have spin \(2S\), with total spin zero or one, giving the minimum and a level one higher. For example the decomposition of two spin-\(a\) factors follows by counting dimensions of successive weight spaces, giving each spin \(0,\ldots,2a\) once. Lowering either sublattice spin costs at least \(2S\ge1\) from the minimum. Thus \(\gamma_4=1\).

## XII.3 Consequence of the comparison

Apply (XII.4) at \(n=\ell,\ t=\beta_0\) from (XI.10). This gives for all sufficiently large integer spins
\[
                  \Delta(S)\ge\frac{S\log 2}{M\tau\,m L^N}.
                                                               \tag{XII.5}
\]
For a bound on all even circumferences take the smaller of this number and the positive minimum on \(4\le m'<\ell\), \(m'\) even, with an empty minimum omitted. Equations (XI.1), (XI.5) give \(H_N=b_*-(2\pi)^{-1}\log b_*+O(1)\). Indeed first \(H_N=b_*+O(\log(2+b_*))\), and then substitute in the logarithm. Since \(\gamma=(\log L)/(2\pi)\) and \(b_*=S/2\), this yields
\[
                  N\log L=\pi S-\log S+O(1).
\]
All preliminary parameters including \(H,m\) are fixed independently of \(S\), and \(M\tau\to1/2\). Thus there exist \(c>0\) and a finite \(S_0\) such that
\[
                     \Delta(S)\ge c\,S^2 e^{-\pi S}
               \qquad(S\in\mathbb Z,\ S\ge S_0).             \tag{XII.6}
\]
If using only the alternative classical input after (XI.3), the same reasoning gives \(N\log L=\pi S+O(\log S)\) and \(\Delta(S)\ge \exp(-\pi S-O(\log S))\). Neither calculation supplies a numerical onset spin or an upper bound. No inference about the remaining finite set is made from the asymptotic bounds.
