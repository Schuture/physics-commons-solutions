# A critical lattice comparison across two different pair sizes

**Proved from [A1, A3, A4, A6](lattice-inputs.md) and the critical bounds.** All correlations in this file are at $\beta_c$. Consider four lattice sites forming pairs $\{x,y\}$ and $\{u,v\}$ of positive distances $s,t$. Suppose the diameter of the four sites is $R$ and all four distances between the two groups are at least $\lambda R$ for a fixed $\lambda>0$. Then
\[
 \boxed{\quad
 \operatorname{Cov}(\sigma_x\sigma_y,\sigma_u\sigma_v)
        \asymp_\lambda \frac{g_s}{d_s}\frac{g_t}{d_t}\,d_R^2.
 \quad}\tag{E1}
\]
The constants can be chosen independently of the ratios $s/t$, $s/R$ and $t/R$. In particular the critical nearest-neighbour energy covariance has logarithmic decay exponent $2E$, $E=3-Y$. The latter exponent is also the one in [Goel, disordered paper Theorem 1.1](https://hexagonmath.org/pdf/2612.03280v1) when the corresponding spin-even dimension is used there. The proof here stays with the lattice definition.

## E1. Four well-separated points

If all six distances are comparable to $R$, with fixed constants, the covariance in (E1) is comparable to $g_R^2$. For the lower bound, first take a large fixed $j$ as in A6. For the nested configuration there with dyadic $r$ the covariance is at least $c_j g_r^2$, by the $v$ growth and the fixed-step spin comparison. Its diameter and minimum distance are both comparable to $r$ since $j$ is fixed. Choose $r\asymp R$.

We explain how (A4) carries this to the given quartet without transporting a pair through a collision. In any fixed compact family of rescaled ordered configurations with all distances bounded below away from zero, the comparison has bounded cost. Indeed any two ordered configurations of distinct points in $\mathbb R^3$ are joined by a path moving one point at a time. First use four auxiliary distinct points avoiding all endpoints, then move to the targets. Each individual path can consist of two straight segments avoiding the three fixed points, by avoiding finitely many rays for the intermediate point. The minimum distance to those points is positive. Subdivide each path into steps of max length less than $1/(10K)$ times this minimum. For all sufficiently large $R$, rounding after multiplying by $R$ makes each move admissible for (A4) with a positive integer radius and its $K$-multiple avoiding the stationary points. The comparison in the needed direction follows by using either endpoint as centre, and by permuting the marks within and between pairs. The same path works for nearby initial and terminal configurations with extra short steps. Compactness in the two sets of possible configurations bounds the number of steps and gives one size threshold. Translate the two configurations first so they belong to fixed bounded sets. The comparison holds in infinite volume by free limits from finite boxes containing all the charts. The upper bound follows from (F1). This proves the assertion at large $R$.

At bounded diameter and distinct sites strict positivity follows directly by switching. Indeed for marks partitioned as $xy|uv$, the covariance includes the nonnegative mass of two disjoint current components joining $xu$ and $yv$ with sources $xu,yv$, respectively, by (F1). The second cross-pairing is also allowed, so we need vertex-disjoint paths realizing at least one of the two cross-pairings. To see existence for at least one choice, take two paths in a large finite box from the set $\{x,y\}$ to the set $\{u,v\}$ with distinct ends. No single vertex separates the two sets since removing any one vertex leaves the box connected. The elementary augmenting path argument with unit vertex capacities gives two paths. Explicitly, split each vertex into an input and an output joined by an edge of capacity one, connect neighbouring outputs to inputs and the source and sink to the desired sets by directed edges of capacity two. If a one-unit path cannot be augmented in the residual graph, the vertices reachable from the source there yield a cut of capacity one, necessarily a split vertex. Cancel reverse flows in an augmentation and discard cycles. For the two paths keep one copy of each path in its prescribed current, disallow every other edge incident to them in both currents and allow exterior vacua. This gives a positive mass uniformly in the exhausting graph, since deleting the fixed vertices changes $Z$ by at most an exponential in their total incident strength. The finite number of shapes then suffices.

## E2. Shrinking a pair to a bond

First suppose the distance $s$ is sufficiently small compared with $R$, by a fixed factor depending on $\lambda,f,k_0$. Let $l$ be the least dyadic radius at least $\max(2^{k_0},s)$ and use the annulus of (A3) centred at $x$. It contains $x,y$ on the inner side, and $u,v$ on the outer side if $s/R$ is small enough and $R$ is large. In the infinite critical state the inner gain for $\{x,y\}$ is comparable to $g_s$.

To check this last assertion, in (A3) use an auxiliary far pair at the two points $x\pm 2^{f+1}l e_1$. All six distances for these four marks are comparable to $s$, so the covariance is comparable to $g_s^2$. The same is true replacing the inner pair by the diagonal pair $b_*$ of (A3). Thus the two lines of (A3) give $D_{\{x,y\}}\asymp g_{2^f l}\asymp g_s$. For the unit bond $b_x$ starting at $x$, the inner gain is $d_{2^e l}\asymp d_s$. All these uses of (A3) pass through free exhaustion, as pinning finitely many sites conditions on a positive probability. For the original outer pair the same $T$ occurs with either inner pair, so
\[
 \operatorname{Cov}(\sigma_x\sigma_y,\sigma_u\sigma_v)
   \asymp_\lambda (g_s/d_s)\operatorname{Cov}(B_{b_x},\sigma_u\sigma_v).
 \tag{E2}
\]
We may apply this independently to each small pair.

Finally, for a unit bond at $x$ and the other marks at distances at least $\lambda R/2$, take instead a dyadic annulus about $x$ with $2^f l$ between $\lambda R/32$ and $\lambda R/16$. Apply the two comparisons of (A3) with the same outer pair. Replacing the unit bond by $b_*$ costs a factor $d_R/g_R$ in expressing the original covariance in terms of the new one. This new pair has diameter comparable to $R$ and is contained within $\lambda R/16$ of $x$. When both small pairs are replaced use disjoint such annuli. One ends with all distances comparable to $R$ and hence covariance comparable to $g_R^2$ by E1 above. Multiplying the factors, and using $g_s/d_s\asymp g_R/d_R$ for any pair already of size comparable to $R$, proves (E1).

For instance (X4) and the ensuing strict relative power improvement imply that when $t$ is comparable to $R$, the covariance in (E1) is at most $C (s/R)^\alpha g_R^2$ for some $\alpha>0$. More precisely its order is $g_R^2(d_R/g_R)/(d_s/g_s)$. This statement concerns positive distances; a repeated spin in either pair makes its product constant.

