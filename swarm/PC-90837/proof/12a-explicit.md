# XIIa. Giving the set of spins without unspecified constants

**Proved, using I–XII.** The cofinite conclusion in XII gives no practical \(S_0\). To remove ambiguity about specifying the set, here is one set defined entirely by integers and rational arithmetic. The proof that it contains a tail uses the analytic comparison. The sizes in its definition need never be reached in a computation.

For integer \(S\ge1\) put \(n=2^{8S},\ t=n/S\). In this definition use the rational spin basis indexed by \(k=0,\ldots,2S\), with \(S^z=S-k\) and
\[
      S^+|k\rangle=k|k-1\rangle,\qquad
      S^-|k\rangle=(2S-k)|k+1\rangle
\]
and zero terms omitted. These matrices are simultaneously similar to the usual ones by rescaling the basis vectors, since each pair of reverse entries has the same product. Thus \(H_N\) is represented by a rational matrix using \(S^z S^z+(S^+S^-+S^-S^+)/2\) on consecutive sites. Define
\[
 \begin{split}
 A&=2TN S(S+1),\qquad K=\lceil16(1+A)\rceil,\\
 B_S(N,T)&=\sum_{k=0}^K
    \frac{\operatorname{Tr}\big[T(NS(S+1)1-H_N)\big]^k}{k!},\\
 {\cal I}&=\left\{S\in\mathbb Z_{\ge1}:
                 400 B_S(n,t)^4\le401 B_S(2n,2t)\right\}.
 \end{split}                                                  \tag{XIIa.1}
\]
The power is taken before the trace, including the identity at \(k=0\).

For every \(S\in{\cal I}\),
\[
          \inf_{l\ge 2^{8S},\ l\ \mathrm{even}}
                   \gamma_l(S)\ge S(\log2)\,2^{-8S}.
\]
Indeed the eigenvalues in the Taylor expansion belong to \([0,A]\) by the bond norm bound \(S(S+1)\) (apply Cauchy–Schwarz to the two lists of the three spin operators on a unit vector). The tail at each eigenvalue is at most \(2(eA/(K+1))^{K+1}\le 2^{-20}\), by the ratio of consecutive terms and \((K+1)!\ge((K+1)/e)^{K+1}\). Thus
\[
  B_S(N,T)\le e^{TN S(S+1)} Z(N,T)
                   \le (1+2^{-20}) B_S(N,T).
\]
The scalar cancels in the ratio \(e^{D(n,t)}\). For \(S\in{\cal I}\) this ratio is at most \((401/400)(1+2^{-20})^4<1+1/200\). Apply (XII.4) and use XII.2 for the finitely many smaller sizes at each such spin.

**Infinitude.** For all sufficiently large integer \(S\), XI gives a seed at \((\ell,\alpha\ell/S)\), \(1/3\le\alpha=M\tau\le2/3\), with \(\log\ell=\pi S+O(\log S)\) by XII.3, even with the weaker classical estimate. Hence \(n/\ell\to\infty\), as \(8\log2>\pi\). Choose \(r=2^k\ell\le n<2r,\ u=\alpha r/S\). By (XII.3), \(D(r,u)\to0\). We have
\[
 \begin{split}
  p(n,t)&\le 2p(n,u)\le8D(r,u),\\
  q(n,2t)&\le 2q(r,2t)\le (4t/u) D(r,u)\le24D(r,u).
 \end{split}
\]
For the first inequality on each line the deleted sum divided by its leading weight is nonincreasing in the exponent, and the defect lies between \(\log(1+s)\) and \(2\log(1+s)\) by XII.1. For the remaining bounds use interpolation in XII.2 and the temporal power norm at \(r\) in the same way. Explicitly \(F(r,2t)\le(2t/u)F(r,u)\), while \(F(2r,2t)\ge(2t/u)(F(2r,u)-p(2r,u))\) by retaining the largest weight. Thus \(q(r,2t)\le(2t/u)(q(r,u)+p(2r,u))\). It follows that \(D(n,t)\le40 D(r,u)\to0\). Consequently
\[
       B_S(n,t)^4/B_S(2n,2t)
                    \le (1+2^{-20}) e^{D(n,t)}<401/400
\]
eventually. This proves analytically that \({\cal I}\) contains every sufficiently large integer. The finite comparison in (XIIa.1) merely specifies the set. There are no pending numerical hypotheses to establish its infinitude.

**Numerical.** `diagnostics/explicit_set.py` checks the rational representation and truncation on tiny rings and the rectangle inequalities on a two-state diagonal model. Increasing the working precision from 100 to 1500 decimal places resolved cancellation when evaluating the spatial log defects of this test model.

