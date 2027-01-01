# An exact acceptance probability

**Status: proof.** There is a closed formula for the normalization of the [local complex field law](local-law.md). It provides a quantitative check on a simulation of the conditioning, and relates that probability to the same operator which dresses the fluctuations.

Let \(a(z)=p(z)/\eta\), so the two signs together have intensity \(a(z)\,dA(z)\,dd\) after phase integration. Put
\[
 C(z,w)=\sqrt{a(z)}\,G(z,w)\sqrt{a(w)}.
\]
It is a positive Hilbert–Schmidt operator on spectral area by the Green energy identity and square integrability of the logarithm. Write \(\lambda_j\) for its eigenvalues with multiplicity. No trace-class assumption on \(C\) is needed. Scale the Poisson intensity by \(t\ge0\), retaining fair signs. Then the probability that *no finite subset has negative flip cost* is
\[
 \boxed{\displaystyle
 P_t(\mathcal A)=\det{}_2(I+t C)
             =\prod_j(1+t\lambda_j)e^{-t\lambda_j}.}                     \tag{N1}
\]
Here the right side defines the regularized determinant. Thus at the physical intensity \(t=1\) the rejection sampler has an infinite-cutoff acceptance rate at least \(\exp[-\|C\|_{\rm HS}^2/2]\), using \(\log(1+x)-x\ge-x^2/2\) for \(x\ge0\). In terms of the original velocity and fluctuation problem the nonsymmetric form of the operator is \(Kp\). The cycle traces of order two and higher coincide by cancellation of the factors \(\eta\) around a cycle.

## 1. A finite volume identity

Fix distinct spectral locations indexed by a finite set \(V\), and form the matrix \(G^0\) with given off-diagonal Green entries and **zero diagonal**. For a sign list \(s\) and nonnegative \(d_i\), write \(A_s(S)\) for the indicator of all the tests (L2) within \(S\). In particular \(A_s(\varnothing)=1\). Define
\[
 B_s(S)=\sum_{U\subset S}(-1)^{|S|-|U|}A_s(U),\qquad
 b_s(S)=\int_{[0,\infty)^S} B_s(S)\prod_{i\in S}dd_i.
\]
All subset sums here include the full set. The integrals are finite. If \(d_i>2\sum_{j\in S\setminus\{i\}} G_{ij}\), feasibility within any subset is unchanged by dropping \(i\) because adding it costs a positive amount. Thus the terms in the alternating sum cancel. Write \(\bar b(S)\) for the average of \(b_s(S)\) over fair independent signs.

We claim
\[
                        \bar b(S)=\det G^0_S,                            \tag{N2}
\]
including the empty determinant 1. To prove this, take a box of log ratios \(-R\le\lambda_i\le R\) at the given spectral points. Partition it by the maximizing sign list of (14) of the main proof. Boundaries have zero volume. In sign coordinates, as in (L7), the resulting domain has \(A_s(V)=1\) and
\[
 0\le d_i\le R-h_i,\qquad h_i=\sum_{j\ne i}s_i s_j G_{ij},
\]
when \(R\) exceeds three times the largest row sum. The other box inequality then holds automatically. The transformation has unit absolute Jacobian, and these upper limits contain the support of every alternating sum on its own coordinates. Expanding \(A_s(V)=\sum_{S\subset V} B_s(S)\), equality of volumes divided by \(2^{|V|}\) reads
\[
 R^{|V|}=\mathbb E_s\sum_{S\subset V} b_s(S)\prod_{i\in V\setminus S}(R-h_i).
\]
Both sides are polynomials agreeing for all sufficiently large \(R\). For \(V\ne\varnothing\), take the constant term. Each expanded product on \(T=V\setminus S\) has one directed edge from every vertex of \(T\) to some other vertex of \(V\). Since \(b_s(S)\) is independent of the signs on \(T\), each vertex of \(T\) must have odd indegree to survive the fair sign average. There are just \(|T|\) edges, so each indegree is one and no edge reaches \(S\). The surviving maps are precisely permutations without fixed points of \(T\). We obtain
\[
 0=\sum_{S\subset V}\bar b(S)(-1)^{|T|}\operatorname{per} G^0_T .        \tag{N3}
\]
This recursion with \(\bar b(\varnothing)=1\) determines the numbers. Substituting the determinants solves it. A contributing permutation of \(V\) consists of cycles, each assignable to the determinant or the permanent. A cycle of length \(k\) has signs \((-1)^{k-1}\) and \((-1)^k\) in the two choices, which cancel. This proves (N2).

## 2. Passage through the Poisson law

Restrict marks first to \(d\le R\), with feasibility event \(\mathcal A_R\). Set \(\Lambda=\int a(z)dA(z)\). The Poisson probability \(P_t(\mathcal A_R)\) is an entire function of \(t\) by its finite-intensity series with prefactor \(e^{-tR\Lambda}\). Expanding this prefactor shows its coefficient of \(t^k\) is
\[
 \frac1{k!}\int_{S^k}\!
     \left(\int_{[0,R]^k}\mathbb E_s B_s(\{1,\ldots,k\})\prod_i dd_i\right)
        \prod_i a(z_i)\,dA(z_i).
\]
Indeed the terms of the exponential integrate the labels omitted from the feasibility test. At fixed \(k\) one can let \(R\to\infty\) in the coefficient. The inner integral is dominated by \(2^k\) times the volume of the support box in §1, integrable since all fixed log powers are integrable (use Hölder on the finite products). Equation (N2) gives the limiting determinant integrand.

To justify the power series identification, for integer \(R\) use the same Poisson expansion on \(d\le R+1\) to estimate
\[
 |P_t(\mathcal A_{R+1})-P_t(\mathcal A_R)|
 \le e^{(|t|-\Re t)(R+1)\Lambda}
       P_{|t|}(\mathcal A_R\setminus\mathcal A_{R+1}).
\]
By §3 of [the local-law proof](local-law.md) the last probability is \(O(e^{-cR})\) uniformly on bounded sets of \(|t|\), for a fixed positive \(c\). Hence there is locally uniform analytic convergence in an open connected neighborhood of the nonnegative real axis, for example \((|t|-\Re t)\Lambda<c/2\). On that axis the limit is \(P_t(\mathcal A)\) by decreasing events.

Finally expand \(\det G^0\) into cycles. A cycle of length \(j\ge2\), after integrating, gives \((-1)^{j-1}\operatorname{tr}(C^j)\). The kernel identity for this trace follows by pairing two Hilbert–Schmidt operators in the trace, using the iterated kernels of \(C^{j-1}\), with Tonelli for the nonnegative kernel. There are \(k!/\prod_j(j^{m_j}m_j!)\) permutations with \(m_j\) cycles of length \(j\), by ordering the labels around each cycle and dividing by rotations and permutations of equal-length cycles. Therefore the limiting series at zero is
\[
 \exp\left(\sum_{j\ge2}\frac{(-1)^{j-1}t^j}{j}\operatorname{tr}(C^j)\right).
\]
It converges near zero since \(\sum\lambda_j^2<\infty\) and equals the product in (N1) there. That product converges locally uniformly to an entire function by square summability. Analytic continuation proves (N1) on the whole nonnegative axis. In the vacuum case both sides equal 1 directly.

### Pair tests alone

**Proved.** Keeping only the two-point tests does not in general give this law. At three points \(-b+i,b+i,i\) with \(b>0\), take signs \(+,+,-\). Then \(G_{13}=G_{23}>G_{12}\). Set \(d_1=d_2=\epsilon\) and \(d_3=2G_{13}+\epsilon\). Both opposite-sign pairs pass strictly, while the full cost is \(3\epsilon+2G_{12}-2G_{13}<0\) for sufficiently small positive \(\epsilon\). This persists on open boxes, which can be taken inside the occupied central patch of the primary example. An independent Poisson draw has positive probability of exactly one point in each box and no others below any given large cutoff. Given this event the probability of a pair violation involving a higher point tends to zero as the cutoff increases, by the same integral estimate in §3 of [local-law.md](local-law.md), or directly by integrating the pair inequality. Thus the distinction has positive probability even for the full process.
