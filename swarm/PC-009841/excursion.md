# Arbitrary inverse powers for both tolerances

**Proved analytically from (A) of [theorem.md](theorem.md).** Fix $\beta>1$. For every fixed $A>0$ one can achieve
\[
                           \mathbb E_U\|Q_U-P_U\|_{\rm TV}
                                    \le m^{-A}                  \tag{1}
\]
eventually in worst-case polynomial time. The degree can depend on $A$ and the fixed physical parameters. Thus TV error and Haar failure fraction can **both** be inverse polynomials of arbitrarily prescribed fixed degrees by Markov. As in the original theorem one may cover finitely many smaller sizes by existence of a finite cutoff. Combining with [fixedplane, §5](fixedplane.md) gives this result for all fixed parameters, including equality at the transition. The proof of (A) is computer-assisted.

In [growth.md](growth.md) small-size errors are summed along the sequence. Here we use a chain with both forward and backward moves on the sequence. An excursion from a single bottom vertex can reach the top with inverse polynomial probability. **Reversibility bounds its arrival distribution even if some intermediate weights are very inaccurate.** This distinction permits a much stronger error bound after moving within the top layer.

## 1. The graph and a random path of circuits

For each attempt first draw an auxiliary path. The bottom layer is the unique state at size zero. For dimensions $j=1,\dots,m$, generate Haar matrices $U'_j$ by the reverse of the construction in [growth, §§1,3](growth.md). At each step independently draw a uniform unit vector in complex dimension $j$, take the isometry sending it to $e_j$ in that proof and apply its inverse to $U'_{j-1}\oplus1$. Conditional on the last column this completes by the uniform map on the complement. Use $k_j=\lceil j k_m/m\rceil$. An edge between layers identifies any lower mask with itself padded by a vacuum at the higher layer.

Then at dimension $m$ move from $U'=U'_m$ to the actual $U$ in $m$ further layers. Factor $V=U(U')^\dagger$ into $m$ unitary factors each differing from identity in rank at most two. Indeed left multiply to align its last column to $e_m$, then the next on the reduced space, and continue down to dimension one. Reverse these steps with the adjoints, beginning at identity, obtaining a sequence $V_0=I,V_1,\ldots,V_m=V$. The second set of layers uses $V_i U'$, $1\le i\le m$. Their vertical edges identify the same strings. Use the same active count $k_m$.

The first set of layers has a law independent of the supplied matrix. When $U$ is Haar, $V$ is independent of $U'$ by right invariance, so every circuit in the second set is Haar marginally, including if any additional random choices in the factorization are independent of the first set and of $U$. Consecutive ideal laws have overlap at least $c_r>0$ by (2) of growth, also in the second set since the rank argument there needs only a rank-two passive update and bounded change of active count.

Write $j_i$ for the dimension of layer $i$ ($0\le i\le2m$), $\pi_i$ for its ideal law, and $w_i$ for a table of estimated weights with
\[
 \delta_i=\sum_s|w_i(s)-\pi_i(s)|,\qquad
 2^{-j_i^2}\le w_i(s)\le1.
\]
Set the bottom weight to one. Obtain the other entries by (A) with a sufficiently high fixed exponent, clipping and flooring as indicated. Assign separate independent coins to every layer and string, reusing the same entry on every visit. This requires only a lazy table of entries actually inspected in that attempt. The floor contributes at most $2^{j_i-j_i^2}$ to the error at positive dimension. On arbitrary failed evaluations use this floor. Thus for every sufficiently large fixed $B$ the specification can give
\[
                 \mathbb E\delta_i\le j_i^{-B}
                                \quad (j_i\text{ large}).        \tag{2}
\]
Here use exponent $B+2$ in (A). This uses the marginal bounds only, including the randomness of the attempt. We justify finite precision at the end.

On the union of the layers use this discrete reversible chain with unnormalized stationary masses $w$ given by the tables.

* With probability $1/2$ take one horizontal step at the current layer by chain $K$ of [mixing, §3](mixing.md) with the table weights. At bottom this is a hold.
* With probability $1/4$ each propose the preceding or following layer. If the specified vertical edge is present, accept with probability the ratio of new weight to old weight capped at one. Otherwise hold.

The vertical conductance of an edge is one quarter of the minimum of its endpoint weights. Every edge has positive conductance, and every horizontal layer is connected by the positive one-bit transitions. Stop upon first return to bottom at positive time or first visit to the top ($i=2m$). A return to bottom on the first step counts as a failure.


## 2. A lower bound on the success probability

Let $J$ be a sufficiently large **constant**, used only in this proof. Call the path with its tables good when
\[
                         \delta_i\le j_i^{-8}
                                      \quad(j_i\ge J).           \tag{3}
\]
We give a deterministic lower bound on success on every good path for large $m$. Constants may depend on $J$.

For a real function $f$ on the graph with values in $[0,1]$ fixed to zero on bottom and one on the entire top, let $\mathcal E(f)$ be the Dirichlet energy with the **unnormalized** reversible weights. Each undirected edge contributes its conductance times its squared difference. Let $D_i$ be the horizontal energy on layer $i$ including the probability $1/2$, and $L_i$ the vertical energy between layers $i,i+1$. Use $\bar f_i=\mathbb E_{\pi_i} f$ and $\sigma_i^2=\operatorname{Var}_{\pi_i} f$. For $i\ge J$,
\[
                   \sigma_i^2\le C_r j_i(D_i+\delta_i).         \tag{4}
\]
Indeed the horizontal energy without the $1/2$ equals
\[
       \sum_t \min_{x_t\in[0,1]}
                 \sum_s w_i(s) A(s,t)(f(s)-x_t)^2 ,
\]
where $A$ is the first, auxiliary-string kernel in the definition of $K$. Changing to $\pi_i$ changes the minimized sum by at most $\delta_i$, since every squared difference here is at most one and the row sums of $A$ are one. Use the ideal gap (3) of mixing.

On the vertical edges take masses $\min(\pi_i(s),\pi_{i+1}(s'))$ on the identified pairs. Their sum is at least $c_r$, and either marginal is dominated by its corresponding ideal law. The sum of squared vertical differences against these masses is at most $4 L_i+\delta_i+\delta_{i+1}$, since changing the two arguments of a minimum changes it by at most the sum of absolute errors. Consequently
\[
 c_r|\bar f_{i+1}-\bar f_i|^2\le
           3(\sigma_i^2+\sigma_{i+1}^2+4L_i+\delta_i+\delta_{i+1}).
\]
Taking square roots, using (4) and Cauchy–Schwarz, we obtain
\[
   |1-\bar f_J|\le C_r m\sqrt{\mathcal E(f)}
                       +C_r\sum_{i=J}^{2m}\sqrt{j_i\delta_i}.
\]
Under (3) the second term is bounded by
$C_r(\sum_{j\ge J}j^{-7/2}+m^{-5/2})$. Choose $J$ large enough and then $m$ large enough that it is at most $1/4$. Also $|\bar f_J|\le C_J\sqrt{\mathcal E(f)}$. Indeed every point of that finite layer can be reached from bottom by a path using only sizes through $J$ with positive conductances bounded below by a constant depending only on $J$. Use the empty strings followed by single flips, the floor and upper weight bounds, and the bounded lengths of these paths. Therefore
\[
                        \mathcal E(f)\ge c'_r m^{-2}              \tag{5}
\]
eventually on good paths, with some positive constant.

Take for $f$ the probability of hitting top before bottom starting at an interior point, with the stated boundary values. Its first-step equation is harmonic in the interior. Thus $w(I-K_{\rm graph})f$ vanishes there, where $w$ acts diagonally. Its sum over the graph is zero by stationarity. Taking its inner product with $f$ gives $\mathcal E(f)$, equal to the negative of its bottom entry, precisely the success probability since the bottom weight is one. This proves the inverse polynomial lower bound.

## 3. Reversing paths and limiting the time

For any fixed table, impose a cap of $m^5$ steps. The probability $\nu(s)$ of reaching the top at string $s$ on an excursion within this cap is at most $w_{2m}(s)$. To prove this, reverse every successful path. Detailed balance gives the probability of the path from bottom as $w_{2m}(s)$ times the probability of the reversed path from that top state. The latter paths end at the first bottom visit and have no intermediate top visit, so their probabilities sum to at most one. This argument works without (3).

The cap loses at most $O_J(m^{-4})$ probability on good paths. Indeed the expected number of visits to an interior state $v$ before one of the hits is at most $w(v)$ by the same reversal of partial paths. Reversed paths from $v$ end at a first bottom hit, even if the forward path reached $v$ several times. Summing over states and adding the initial step bounds the expected duration by $1+\sum_{\rm interior} w=O_J(m)$ using (3) on high layers and the trivial bounds on the fixed lower layers. Apply Markov. This preserves a success probability of at least $c'_r/(2m^2)$ on good paths.

For the first $m$ layers the entire construction is independent of $U$. By (2) and the union bound the probability of a violation of (3) among them is at most $\sum_{j\ge J}j^{8-B}\le1/8$, increasing $J$ as necessary. For the other layers the probability of a violation averaged over $U$ is at most $m^{9-B}$. Hence outside a set of Haar probability at most $8m^{9-B}$ their conditional failure probability given $U$ is at most $1/8$. Thus on every other $U$ a fresh attempt succeeds with probability at least $c'_r/(4m^2)$. One can use $m^4$ independent attempts, with any output on exhaustion. The mean exhaustion probability is at most
\[
                         8m^{9-B}+\exp(-c'_r m^2/4).
\]

## 4. Horizontal mixing after success

When a path reaches top, run $m^2$ steps of $K$ on that layer using the **same table**, then output the resulting string. Let $w,\pi,\delta$ denote the top weights, ideal law and error of the final layer, and $K_w,K_\pi$ the two horizontal kernels. For any subprobability $\nu\le w$, set $\nu_0=\min(\nu,\pi)$ pointwise. Then $\|\nu-\nu_0\|_1\le\delta$. Starting at $\nu_0$, every iterate by the ideal chain is bounded by $\pi$. The stationary mean one-step TV error is at most $\delta$ by (4) of [continuation](continuation.md), or by normalizing each fiber of the auxiliary string and charging the mass difference a second time in $\ell^1$. Telescope with the ideal steps first. The ideal chain mixes from this dominated subprobability by (3) of mixing, as in growth §2. Thus
\[
                   \|\nu K_w^{m^2}-\nu(1)\pi\|_1
                            \le (2+2m^2)\delta+e^{-\Omega_r(m)} . \tag{6}
\]
This holds regardless of how bad the tables on intermediate layers might be.

Apply (6) to the arrival subprobability from §3, conditionally on the path and tables. Integrate over them. When summing over the attempt number, the chance given $U$ that each attempt is even made is bounded by one, with fresh coins and auxiliary path at the new attempt. The contribution of each attempt to mean error is therefore at most the expectation of the right side of (6). By (2) and the exhaustion bound, choosing for example $B>A+20$ proves (1) with power slack. All powers of $m$ used to cap attempts and lengths are universal.


## 5. Finite inputs, arithmetic and caps

Here are details of a finite implementation. All table entries can be dyadic with a polynomial number of bits as in (A), increasing the internal accuracy before flooring. The lower bound on each entry permits forming all ratios by rational operations of polynomial bit cost. Each discrete transition uses only $O(m)$ entries. For fixed $A$ round the categorical draws with total TV error $o(m^{-A})$ over the polynomial cap on steps, for instance using a dyadic mesh of step below $2^{-m^2}$ eventually. Use a fresh lazy table for each attempt. The number of table entries ever generated is bounded by a polynomial. The full tables are only a coupling device for the proof.

For the continuous random circuits, first define the comparison process with exact unit vectors and exact Haar $U$. Generate each new column by normalizing a vector of independent complex normal entries. It can be coupled to polynomial-bit draws as follows. Take a radius $\sqrt{-\log T}$ for uniform $0<T<1$, phase $2\pi T'$ for an independent uniform $T'$, and use fresh pairs for each complex coordinate. Except with probability $O(m^6 2^{-m})$ over all attempts, $T$ is at distance at least $2^{-m}$ from both endpoints at every draw. These elementary functions, and normalization, can then be evaluated with $2^{-m^D}$ errors for any fixed sufficiently large $D$ at polynomial cost. Round the uniforms on a correspondingly finer dyadic grid and use a fallback on the exceptional near-endpoints. For instance the derivative of $\sqrt{-\log T}$ on $[2^{-m-1},1-2^{-m-1}]$ is bounded in absolute value by $2^{2m+2}$, and the column norm is at least $2^{-(m+1)/2}$ there. Extra guard bits polynomial in $m$ allow these errors.

For the alignment of each column choose the sign by an independent threshold as in growth §3. Use the same rule in the factorization of $U(U')^\dagger$. Condition on all earlier choices before each threshold. The probability of lying within $2^{-m^2}$ of a threshold is $O(2^{-m^2})$ when using a dyadic threshold of mesh at most $2^{-m^2}$. Otherwise the choice is stable under errors below this distance. The rational updates have denominators bounded below by a fixed positive constant and polynomial Lipschitz bounds. Over all stages polynomial guard bits suffice to supply every table with its prescribed accuracy. Comparisons can have fallback caps when bounds are exceeded. In particular the first path can be computed entirely before using $U$, as required for its independence.

To make the estimates explicit even on an exceptional event in this coupling, consider artificial tables for which a failed matrix approximation is replaced by sufficiently accurate rounding of its exact comparison matrix. Do this separately on the first path before the bridge, so that the first tables stay independent of $U$. These tables satisfy (2) by the uniform input margins in (A), because the exact comparison matrices have the required marginal laws, and table coins are fresh. On the successful coupling event they agree exactly with the implemented tables. The total failed coupling probability is smaller than any inverse power. This argument avoids multiplying a rounding failure probability by a worst-case sum over all masks. The output TV error includes only the failed coupling probability and the discrete draw errors. With the power slack of §4 this proves (1).

The procedure runs from size zero. It does not need to know $J$ or the constants in (5) to choose its loops. The proof of the evaluator still uses constants by existence, and (1) is eventual. The all-size guarantee for fixed exponents again follows by a finite switch using enumeration.

