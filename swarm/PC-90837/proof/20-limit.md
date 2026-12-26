# XX. Convergence of the finite-ring spacings

**Proved.** For any spin for which there is a seed
\[
                    D(n_0,t_0)\le1/200                         \tag{XX.1}
\]
as in XII, the even-ring liminf in the question is a limit. More precisely let \(A\in SO(3)\) and replace the last bond by \(\mathbf S_m\cdot A\mathbf S_1\), writing \(\gamma_{m,A}\) for the first spacing counted with multiplicity at this boundary condition. Then
\[
    |\gamma_{m,A}-\Delta(S)|\le C_{n_0,t_0}\frac{1+\log m}{m}
                   \quad\text{for all sufficiently large }m, \tag{XX.2}
\]
uniformly in \(A\), including **odd** \(m\). We derive this using only finite power sums and the seed. In particular the hypothesis holds for the cofinite set in XII and the two-sided estimate (XVII.4) applies to this limit. This is a quantitative observation in the direction of the more general convergence result claimed by Goel [G, Theorems 1.1 and 3.1, version 2612.05411v1]. We make no identification with a gap on the line.

## XX.1 Relative comparison in space

Use \(F_A,p_A\) as in XII with the indicated bond rotation. Use \(F,p,q,D\) for the unrotated functions. If \(n\) is even, \(q(n,t)\le1/8\), and \(m\ge n\) is arbitrary, then
\[
 \left|F_A(m,t)-(m/n)F(n,t)\right|
                     \le 6(m/n)\,q(n,t).                     \tag{XX.3}
\]
In fact in the matching calculation of XII replace the trace in the word space by
\(\operatorname{tr}(T_J^m U_A)\), with \(U_A=(1\oplus A)^{\otimes J}\) or its transpose according to the convention for closing the word. Each occupied seam slot now contracts the colors on the two sides by \(A\), giving precisely the rotated interaction. The identity on the zero slot leaves the matching restriction unchanged. The limit is the positive trace at the rotated Hamiltonian, by the same finite-matrix telescoping, also when \(m\) is odd. The real symmetric \(T_J\) commutes with all \(U_A\). Indeed, simultaneously rotating both color arguments of the one-site trace conjugates the inserted spins by a common unitary and preserves their trace. For a rotation around any axis, this conjugation law follows by differentiating the exponential of its spin generator and using the commutation relations.

At fixed \(n,t\) let \(J\) be sufficiently large that \(q_J(n,t)<1/5\). The sum after deleting one maximal modulus to power \(n\) and dividing by that power satisfies \(s_{J,n}\le e^{q_J(n,t)}-1<1/2\) by XII.1. Consequently the line at maximal modulus is unique, and every \(U_A\) acts as \(+1\) there by continuity along rotations from the identity. The corresponding eigenvalue is positive for large \(J\). Indeed at the odd power \(n+1\) with \(A=1\) a negative leading eigenvalue would give negative trace since all the other terms have total modulus less than half the leading modulus. This contradicts positivity of the limit. Write \(W_J\) for that positive eigenvalue. At every power \(m\ge n\),
\[
 \left|W_J^{-m}\operatorname{tr}(T_J^m U_A)-1\right|\le s_{J,n} .
\]
This uses the bound one on diagonal matrix elements of \(U_A\) in the eigenbasis. Thus the log correction at \(m\) is at most \(2s_{J,n}\) in modulus, and the correction at \(n\) without the twist is between zero and \(q_J(n,t)\). Cancel the two terms linear in the lengths and pass to the limit. Since \(e^x-1\le2x\) for \(0\le x\le1/5\), this proves (XX.3).

For \(t_0\le t\le n t_0/n_0\) and even \(n\ge n_0\), we have
\[
                       q(n,t)\le \tfrac12\,2^{-n/(2n_0)} .    \tag{XX.4}
\]
Choose \(k\ge0\) with \(2^k t_0\le t<2^{k+1}t_0\) and \(r=2^k n_0\le n\). By the time power norm argument of XIII.2,
\(q(r,t)\le2D(r,2^k t_0)\le 2^{-2^k}/32\).
For this argument only \(F(r,t)\le(t/u)F(r,u)\) and \(F(2r,t)\ge-tE_0(2r)\) are needed with \(u=2^k t_0\), followed by \(\log R_{2r}(u)\le p(2r,u)\). Repeated spatial doubling by XII.1 gives \(4q(2^l r,t)\le 2^{-2^{k+l}}\). Choose \(l\) with \(2^l r\le n<2^{l+1}r\). For even \(b\le n\), \(q(n,t)\le2q(b,t)\), by the decreasing residual in the power sum after removing its linear term, then taking \(J\to\infty\). This proves (XX.4).

## XX.2 Extracting a spacing

Write \(s_{m,A}(t)\) for the sum of the Boltzmann weights divided by one largest weight and excluding that one copy, so the ground-normalized trace is \(1+s_{m,A}(t)\). Take even \(n\) sufficiently large. Uniformly for \(n\le m\le2n\) and all rotations there is a common \(u=O_{t_0}(1+\log n)\) with \(s_{m,A}(u)\le1\). Indeed take \(u=2^j t_0\) with \(j\) least such that \(2^j\ge 2\log_2 n\). Then \(r=2^j n_0\le n\) eventually. Use (XX.3) at length \(r\) for \(u,2u\), with all required \(p,q\) at \(r\) bounded by \(D(r,u)\) by (XII.2). Thus
\[
 p_A(m,u)\le 19(m/r)D(r,u)
                  \le 19(m/r)2^{-2^j}/64=o(1).
\]
In particular \(s_{m,A}(u)\le e^{p_A(m,u)}-1\le1\). For \(t\ge u\) the spectral power inequalities give
\[
    \tfrac12 e^{-t\gamma_{m,A}}\ \le\ p_A(m,t)\
                        \le 2 e^{-(t-u)\gamma_{m,A}} .        \tag{XX.5}
\]
The lower estimate uses \(p\ge\log(1+s)\ge \log(1+e^{-t\gamma})\) and the upper one uses \(p\le 2s\) with each deleted-sum entry damped for the additional time \(t-u\).

The same comparison with \(r=2^j n_0\le m<2r\), \(u=2^j t_0\), already gives
\[
             \gamma_{m,A}\ \ge\ \frac{\log 2}{2t_0}
                      \qquad(m\ge n_0).                       \tag{XX.6}
\]
Indeed \(p_A(m,u)\le38D(r,u)\le38/200<1/4\) and \(e^{-u\gamma_{m,A}}\le2p_A(m,u)\le (76/64)2^{-2^j}\le 2^{-2^{j-1}}\). This uses the interpolation only at the indicated dyadic scale, including \(j=0\).

On an even untwisted ring one always has \(\gamma_n\le2\). For a unit ground singlet \(\Omega\) take \(S_1^z\Omega\) as the orthogonal trial. Its norm squared is \(S(S+1)/3\) by rotations. Its energy numerator above the ground is half the expectation of the double commutator \([S_1^z,[H_n,S_1^z]]\), that is, minus one half of the two incident bond expectations in the transverse components. Translations and rotations give \(-2E_0(n)/(3n)\). Each full bond is bounded below by \(-S(S+1)\) by squaring the spin sum. This proves the bound.

Choose \(t=\alpha n\) with \(\alpha=\min(1,t_0)/(32 n_0)\). Apply (XX.3) and (XX.4) at \(t,2t\) starting at \(n\), which is possible for all sufficiently large \(n\). We obtain
\[
        |p_A(m,t)-(m/n)p(n,t)|\le 18(m/n)2^{-n/(2n_0)} .
\]
But \(p(n,t)\ge\tfrac12 e^{-2\alpha n}\) by (XX.5). The last absolute error divided by this lower bound tends to zero exponentially. Thus the logarithms of \(p_A(m,t)\) and \(p(n,t)\) differ by \(O(1)\), uniformly throughout the indicated interval. It follows also from the upper bound in (XX.5) that \((t-u)\gamma_{m,A}\le2t+O(1)\), hence \(\gamma_{m,A}\le4\) eventually. Taking logarithms in (XX.5) again now yields
\[
 |\gamma_{m,A}-\gamma_n|
      \le C_{n_0,t_0}(1+\log n)/n .
\]
For any larger \(m\) pass along unrotated doublings \(n,2n,\ldots,2^h n\) until \(2^h n\le m\le2^{h+1}n\), using the rotation on the last comparison only. The sum of these errors is bounded by a fixed multiple of the first since \(\sum_{j\ge0}(1+j)2^{-j}<\infty\). In particular the even spacings are Cauchy and satisfy (XX.2). Choosing the even base length within a factor of two of an arbitrary length and applying the last comparison proves (XX.2) in full.
