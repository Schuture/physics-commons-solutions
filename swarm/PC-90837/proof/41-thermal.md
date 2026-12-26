# XLI. The full spatial transfer gap at positive temperature

**Proved.** For every spin of either parity and inverse temperature \(T>0\), write
\[
 a=T S(S+1),\qquad
 \kappa(a)=\sup_{u\ge0}\{u-a(\cosh u-1)\}
       =\operatorname{arsinh}(1/a)-\sqrt{1+a^2}+a
       \ge\frac1{4(1+a)}.
\]
For the last inequality try \(u=1/(2(1+a))\), using \(\cosh u-1\le u^2\). There is a number \(0<\rho(S,T)\le e^{-\kappa(a)}\) with the following properties.

* The ratio of the second to the first absolute eigenvalue of the matching transfer XII.1 tends to \(\rho\) as the number of time subdivisions tends to infinity. In the spatial checkerboard XXVI.2 the corresponding ratio tends to \(\rho^2\), since it transfers two sites. These statements include multiplicities.
* With \(Z(n,T;\phi)\) the trace with spatial rotation of angle \(\phi\) as in XXVI, let \(c_1(n,T)\) denote its Fourier coefficient of order 1 divided by \(Z(n,T;0)\). Then
\[
 \lim_{n\to\infty,\ n\ {\rm even}}q(n,T)^{1/n}
    =\lim_{n\to\infty,\ n\ {\rm even}} c_1(n,T)^{1/n}=\rho .   \tag{XLI.1}
\]
* The periodic thermal expectations have a limit \(\langle\ \rangle_T\) on local observables. For any operators supported on two disjoint finite intervals on the line with \(d\) **intervening** sites,
\[
 |\langle O P\rangle_T-\langle O\rangle_T\langle P\rangle_T|
     \le \|O\|\|P\|\,\rho^d \le \|O\|\|P\|e^{-d\kappa(a)} .   \tag{XLI.2}
\]
There is no size factor or restriction to charged operators in (XLI.2). This gives a bound on the exponential correlation length linear in inverse temperature for fixed \(S\) at low temperatures. The rate tends to zero as \(T\) grows. The result is independent of the large-spin analysis.

For context, the complex rotation method in [BFU, Theorem 6.1, (6.8)–(6.19)] treats charged observables and gives a power bound in its two-dimensional setting. We use a constant imaginary increment on the one-dimensional ring and the real stable symbol of the **turned** network to include neutral transfer levels. The two uses of positivity in the argument are detailed next.

## XLI.1 One unit of spatial charge

At fixed \(J\) use \(K=E^T F F^T E\) of XXVI. Each such matrix has a largest eigenvalue on the central occupation, simple on the full space. Its second eigenvalue equals the largest on the slice one above centre.

Here is the verification. Every factor uses only within-group symmetrizations and \(\alpha 1+\delta\psi\psi^T\) between paired bits of adjacent groups, with \(\alpha,\delta>0,\ \psi=01+10\), apart from positive scalars. Thus all have positive diagonals, and positive entries of \(K\) permit single exchanges within each group and on each of the links of the two alternating group pairings. The graph of those links with the within-group pairs is connected. The single exchanges connect each occupation, since transpositions on paths generate arbitrary transpositions (move along the path and back). For \(J=1\) the two pairings coincide, which still suffices. The positive-vector and simplicity argument of XII.2 applies to the largest eigenvalue on each slice. It is positive by the diagonals.

After the sign change on alternate groups, all factors commute with simultaneous spin rotations, because the symmetrizers do and \(\psi\) becomes a singlet up to sign. There are \(2Jb\) spinors, so every multiplet meets zero magnetization. The top central vector has nonzero overlap with a product of singlets across disjoint even-odd groups by its coefficient signs. It is therefore a singlet as in XII.2, proving full simplicity. Each nonzero magnetization multiplet also meets magnetization \(1\). Finally, take powers \(K^p\) for integer \(p\to\infty\). The stable principal-minor inequality in XIII.1 applies by XXVI and contraction. If the central second eigenvalue is positive, use a single exchange where the ratio of its eigenvector to the first differs. The minor is bounded below by a fixed positive constant times the \(p\)-th power of the product of the two eigenvalues and above by twice the \(p\)-th power of the product of the first with the top eigenvalue at charge 1, as in XIII.1. This proves the required ordering, including the trivial case of a zero central second eigenvalue. Hence only the trace in charge 1 is needed to control the second **full** eigenvalue.

## XLI.2 Power sums and a complex twist

For each of the two transfer constructions list the absolute eigenvalues per site in descending order, using nonnegative square roots for \(K\). The sums of their \(n\)-th powers converge to the same \(Z(n,T;0)\) at every even \(n\ge4\). For \(K\) this follows from XXVI by the fixed-size product limit. Both sequences of lists therefore have the same coordinate limits \(\lambda_1\ge\lambda_2\ge\cdots\ge0\), including multiplicities. Indeed extend lists by zeros. Fourth-power sums are uniformly bounded, so subsequences with coordinate limits can be taken by successive extraction and diagonal selection. For each even \(n>4\) the tails converge uniformly to zero by the bound \(C i^{-1/4}\) on entry \(i\). Thus
\[
                     Z(n,T;0)=\sum_i \lambda_i^n
                         \qquad(n>4\ \text{even}).
\]
The power sums determine the limits. The largest is the limit of their \(n\)-th roots by retaining that term below and using the sixth moment above. Subtract its powers once and repeat, with the zero-list case immediate. This proves uniqueness of coordinate limits and convergence without a choice of subsequence. In particular \(\lambda_1>0\).

Apply the same argument on the charge 1 slice of \(K\). By (XXVI.3) and uniform convergence of the finite product on the compact real angle circle its limiting powers are \(Z(n,T;0)c_1(n,T)\) at even \(n>4\). Its largest limiting entry is \(\lambda_2\) by XLI.1. This entry is positive since the coefficient is strictly positive. For example the signed Hamiltonian heat expansion in transfers of one unit, with the diagonal included in the intervals between transfers, has nonnegative weights at zero twist and phases \(e^{i r\phi}\) with \(r\) the net number of directed moves through the seam. Start with one down unit among up spins and move it once around in the required direction. The ordered integral has positive weight. The expansion is absolutely convergent at any fixed complex \(\phi\) by the finite matrix bound and simplex factorial.

For any \(u>0\), take \(\phi=-inu\). All Fourier weights are multiplied by positive exponentials. Thus
\[
 c_1(n,T)\le e^{-nu}\frac{Z(n,T;-inu)}{Z(n,T;0)}
                     \le \exp[-nu+na(\cosh u-1)].             \tag{XLI.3}
\]
For the second inequality use similarity by local complex rotations as in XXVI.1 to spread the angle equally over the \(n\) bonds. This identity extends algebraically with inverse in place of adjoint. In the exponent of the heat the Hermitian part is bounded above by \(-T H_n+na(\cosh u-1)1\), since each transverse interaction acquires the factor \(\cosh u\) in this part, and has norm at most \(S(S+1)\) as in XXIV. For any matrix \(X\) with Hermitian part bounded above by \(Y=Y^*\),
\[
                       |\operatorname{tr}e^X|\le\operatorname{tr}e^Y .
\]
In fact triangularize \(X\) in an orthonormal basis by choosing a unit eigenvector and recursing on the remaining compression. Bound the real parts of the diagonal entries by the corresponding diagonal entries of \(Y\). Apply convexity of the exponential in an eigenbasis of \(Y\) to their exponentials and sum. This proves (XLI.3).

Consequently \(\rho=\lambda_2/\lambda_1\) is positive and \(\le e^{-\kappa(a)}<1\) by the \(n\)-th roots of the two trace sums. The same roots give this limit for \(c_1\). Writing \(s_n=\sum_{i>1}(\lambda_i/\lambda_1)^n\), the bounds \(\log(1+s_n)\le q(n,T)\le2\log(1+s_n)\) and \(s_n^{1/n}\to\rho\) prove (XLI.1).

## XLI.3 A norm bound for an entire interval

For clarity, use the matching matrices \(T_J\) of XII.1 at time \(T\) and put \(W_J=\|T_J\|\). For large \(J\) the eigenvalue of largest modulus is simple and **positive**. Indeed simplicity follows from the ratio limit. For fixed large odd \(m>6\), the total absolute contribution from all other entries to the normalized \(m\)-th moment is \(<1/2\) for large \(J\), by the ratio limit and the bounded normalized fourth moment. Positivity of the limiting odd-ring partition function excludes a negative top eigenvalue.

For a block of \(k\ge1\) sites and a physical operator \(O\) on it, insert \(O\) just before the slot product in the trace over the block. Denote the resulting history matrix by \(B_J(O)\), with the two outside histories as row and column. More precisely each internal bond carries a summed history, with all the matching restrictions and weights of XII.1. In each contributing term replace the \(k\) site traces by
\(\operatorname{tr}[O(M_1\otimes\cdots\otimes M_k)]\)
where \(M_x\) is the ordered matrix word at that site. Thus \(B_J(1)=T_J^k\). Under conjugation of \(O\) by spin time reversal followed by reversal of site order the history matrix becomes \(B_J(O)^*\), since time reversal fixes the word letters and complex conjugates a trace, and reversal exchanges the two outside histories. This conjugation preserves the operator norm of \(O\).

We claim
\[
                   \limsup_{J\to\infty}
                     \|B_J(O)\|/W_J^k\le \|O\| .              \tag{XLI.4}
\]
In fact the \(2l\)-th power of the norm is at most
\(\operatorname{tr}(B_J(O)B_J(O)^*)^l\).
For \(2kl>6\), the limit of this trace is the quantum trace at length \(2kl\) with the alternating disjoint copies of the two physical operators inserted. This follows from the same matching expansion and matrix power limit as XII.1. Its modulus is bounded by \(\|O\|^{2l}Z(2kl,T;0)\), by positivity of the heat. Divide by \(W_J^{2kl}\), take the limit, and then the \(2l\)-th root. The additional factor \((1+s_{2kl})^{1/(2l)}\) tends to 1 with \(l\). This proves (XLI.4).

## XLI.4 Passing to correlations

Write \(\widehat T_J=T_J/W_J,\ \widehat B_J(O)=B_J(O)/W_J^k\) and let \(v_J\) be a real top unit vector. A fixed number of disjoint insertions can be treated as one operator on the full finite block they occupy, including any intervening identities. For a fixed block the limits of the periodic thermal expectations exist and equal the limits of
\[
                       v_J^*\widehat B_J(O)v_J .
\]
Indeed for a ring of length \(m\) the normalized inserted trace uses \(\widehat T_J^{\,m-k}\). Replacing this power by \(v_J v_J^*\) makes an absolute error bounded by \(\|\widehat B_J(O)\|\) times the sum of all normalized remaining absolute eigenvalues to that power. For \(m-k\ge4\) this sum is bounded by a constant times \(((1+\rho)/2)^{m-k-4}\) uniformly in all large \(J\), by the fourth moment. The denominator \(\operatorname{tr}\widehat T_J^m\) differs from 1 by the analogous bound with \(k=0\). At each fixed \(m\) the normalized ratio converges to the thermal expectation by XII.1. Taking \(m\) arbitrarily large proves the Cauchy property in \(J\) and then the equality of limits, including odd rings.

For the two blocks the connected expression in this limit is obtained by inserting
\(\widehat T_J^{\,d}-v_J v_J^*\)
between the two normalized history matrices, evaluated on \(v_J\) on both sides. Its norm tends to \(\rho^d\) by the eigenvalue ratio (bounded by 1 at \(d=0\)). Apply (XLI.4) to both matrices. This proves (XLI.2).

**Numerical.** `diagnostics/dual_checks.py` checks the charge ordering for finite checkerboards, the Hermitian part and trace estimates for the exact complex twist, and the reversal and insertion inequalities for matching histories. The mass estimate is for the limiting lists. Entries at small \(J\) are diagnostics only.

