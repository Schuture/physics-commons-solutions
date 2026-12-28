# From average evaluation at fixed parameters to sampling at those same parameters

**Proved analytically.** The error need only be controlled at the specified fixed filling and squeezing. There is no uniformity requirement along a squeezing path.

Suppose $k_j=\lceil\alpha j\rceil$ and $r>0$ is fixed. Write $\pi_j$ for the full physical law at $j$ modes and those parameters. Suppose for Haar $U_j$ there is a worst-case polynomial-time evaluation of nonnegative weights satisfying
\[
         \mathbb E\sum_s |w_j(s)-\pi_j(s)|\le j^{-12}            \tag{1}
\]
eventually. The expectation can include independent evaluation randomness. Use actual supplied entries with a sufficient polynomial bit allowance, including sufficiently precise approximations to exact Haar matrices (details at the end). Assume the active counts are available at the intermediate sizes, or use the version with bounded rounding differences below. Then for every fixed TV and Haar tolerances there exists a worst-case polynomial sampler for all sizes. The use of (1) at small dimensions may be replaced by finite enumeration. This result is asymptotic as to the switch size.

## 1. Nested Haar matrices with overlapping laws

Start with the supplied $U_m$. Downwards, use its last column $u=U_j e_j$ and a unitary $V_j$ mapping $u$ to $e_j$ and acting as identity off their complex span. Write
\[
                        V_j U_j= U_{j-1}\oplus1 .
\]
Choose $V_j$ depending on the column alone. Then $U_{j-1}$ is Haar by the conditional Haar law on the complement. At the new size keep the first $k_{j-1}$ active inputs. Upwards view $\pi_{j-1}$ as a law on $j$ sites with the last bit vacuum. Uniformly in the matrices,
\[
                         \sum_s \min(\pi_{j-1}(s),\pi_j(s))
                                              \ge c_r>0 .        \tag{2}
\]

Indeed the pair matrices of these two normalized pure squeezed states have operator norm at most $\lambda=\tanh r<1$, and differ by rank at most five. The active count changes by at most one, and the passive update costs at most four in rank by telescoping. For symmetric matrices $A,B$ of these norms the modulus squared of the state overlap is
\[
 \frac{\det(I-A^\dagger A)^{1/2}\det(I-B^\dagger B)^{1/2}}
                                  {|\det(I-A^\dagger B)|}.
\]
This follows by Gaussian pairing of the two exponentials in Bargmann space as in logdegree.md, with norm convergence from $\lambda<1$. Each ratio of the denominator to one of the two determinants before its square root is bounded by $[1+2\lambda^2/(1-\lambda^2)]^5$, by factoring out the positive matrix and using rank. Thus the squared overlap is bounded below. Measurement affinity $\sum\sqrt{\pi_j\pi_{j-1}}$ is at least the overlap modulus by Cauchy–Schwarz on each outcome. The sum of the minima is at least half the squared affinity by Cauchy–Schwarz on the minima and maxima. This proves (2).

Only a bounded change of the active count was needed. In particular if only $k_m$ and $m$ are used to choose the lower counts, one can take $k_j=\lceil j k_m/m\rceil$. This version needs (1) uniformly at bounded rounding changes in the active count. All results used with it below have that uniformity.

## 2. Recycling after a rejected transition

For fixed matrices, first use ideal weights. Start a stage with an exact $\pi_{j-1}$ draw and call it $s$. Accept the move to size $j$ with probability
\[
                         \min(1,\pi_j(s)/\pi_{j-1}(s)).
\]
On failure run the ideal local chain of [mixing.md](mixing.md) at size $j-1$ for $j^2$ steps, then try again. Use at most $j$ trials. Upon acceptance run the ideal chain at size $j$ for $j^2$ steps. On exhaustion output any fallback at that size.

The subprobability entering any trial is bounded by $\pi_{j-1}$ pointwise, since the rejections only remove mass and the old chain is stationary. The accepted part is bounded by $\pi_j$. Any subprobability bounded by the target, after $j^2$ steps, differs in half the $\ell^1$ norm from the same mass times the target by $e^{-\Omega_r(j)}$ by (3) of mixing.md. This follows by $L^2$ contraction on the orthogonal complement of constants, with initial norm at most one. Thus the mass still trying after another trial is at most $1-c_r$ times its previous value plus $e^{-\Omega_r(j)}$, by (2), also at the first trial with zero additive error. The exhaustion and the total mixing errors at the new size are $e^{-\Omega_r(j)}$. The domination properties continue throughout each ideal chain segment.

Use approximate weights in every local conditional and in the acceptance test, with any fallback for zero denominators. The stationary mean one-step TV error is at most the $\ell^1$ weight error by (4) and its proof in [continuation.md](continuation.md). For the acceptance error use, for $a,b$ the old and new probabilities and $a',b'$ their estimates,
\[
      a\,|\min(1,b/a)-\min(1,b'/a')|
                             \le 2|a-a'|+|b-b'|.
\]
This follows by first changing the outside mass to $a'$, then comparing the two minima. It includes zero cases, and the estimates at $j-1$ have their prescribed extension by zero. Telescoping with exact transitions first, use the preceding pointwise dominations. At fixed circuits the stationary mean errors at both sizes bound the contributions, with at most $O(j^3)$ calls to transitions. Hence by the Haar marginals and (1), the mean TV error of the implemented stage starting exactly at the smaller law is at most
\[
                             O_r(j^{-9})+e^{-\Omega_r(j)} .
\]
Fresh evaluation randomness is allowed by averaging on each fiber as in recursive.md. Take dyadic draw errors smaller than $j^{-13}$ per kernel. The same conclusion holds.

Begin at any sufficiently large **constant** size $j_0$ by the arbitrary-accuracy finite fallback of containment.md, also using this method if $m<j_0$. Stage errors add by TV contraction for each fixed nested family, hence also in Haar mean. The tail sum can be made smaller than any fixed fraction of the product of the desired TV and Haar tolerances by the choice of $j_0$. Use Markov. The procedure has polynomially many operations including retries, since a retry calls only a local chain. Calling the entire sampler recursively on each retry could give an exponential cost.

## 3. Precision

Use the complex rank-one update
\[
        V= I-\frac{(u-v)(u-v)^\dagger}{1-u^\dagger v},
        \qquad v\in\{e_j,-e_j\},\quad
                         \operatorname{Re}u^\dagger v\le0 .
\]
It is unitary by $\|u-v\|^2=2\operatorname{Re}(1-u^\dagger v)$ and sends $u$ to $v$. Restore the sign on the last coordinate. Either choice with $\operatorname{Re}u^\dagger v\le1/2$ is adequate. To avoid comparison issues choose the sign with a fresh threshold in $[-1/4,1/4]$ on a dyadic grid of mesh $2^{-m^{C}}$ for a sufficiently large fixed $C$, taking $v=-e_j$ above the threshold. In the exact nested process each new threshold is independent of the current column. With errors below the mesh the probability of any ambiguous comparison is $O(m2^{-m^C})$. All these maps on successful comparisons have bounded polynomial Lipschitz constants, so polynomially many guard bits suffice over $m$ levels. Every exact nested matrix still has the correct Haar marginal. The bounds for the implemented evaluator must hold on sufficiently accurate inputs, as in recursive.md, with truly independent threshold coins for any of its own stabilized comparisons. Thus construction errors can be made negligible in the claimed cost.

