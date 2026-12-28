# A full-mask generator attaining the entropy rate

**Proved analytically.** For all fixed parameters and every $\epsilon>0$ we give a polynomial-time generator $Q_U$ of individual full masks using a constant number of matrix-vector products (at fixed $\epsilon$), with
\[
                   \limsup_m m^{-1}\mathbb E_U
                           D(P_U\|Q_U) < \epsilon .               \tag{1}
\]
$P_U$ denotes the target law. This approximation criterion is much weaker than total variation. In fact in the region $\beta>1$ these particular constant-query generators have TV tending to one by the direct argument in Section 3 below. They illustrate the cost of the distinction. All entropy and relative-entropy statements use natural logs. The matrix-vector count is in the real-arithmetic oracle model, with products by either $U$ or its adjoint. A finite-precision implementation uses polynomial time.

## 1. Construction and analysis

Fix a small rational $g>0$. Select a predetermined set $H$ of $\lfloor gm\rfloor$ modes and draw a scaled Gaussian heterodyne vector there exactly as in [iteration.md](iteration.md), Section 2, by generating an independent input Gaussian and taking one forward product. Retain just the entries on $H$. We will first generate clicks on its complement. Partition that complement in a fixed order into finitely many predetermined blocks with fractions tending to the increments of a partition
\[
                     0=f_0<f_1<\cdots<f_n=1-g .
\]
At block $j$ use the estimator in iteration.md with fractions $f_{j-1},g$, observations on $H$ and already generated bits. For each mode $i$ of the block compute
\[
       \widehat P_i=\left[\frac{d}{1-Q_*}
                 \exp\left(-|A_i|^2/(1-Q_*)\right)\right]_{\gamma}^{1-\gamma},
\]
where $Q_*$ uses these same fractions and brackets clip to the given interval, $0<\gamma<1/2$. Draw the whole block **independently conditional on the past** with no-click probabilities $\widehat P_i$. After the last block, discard the heterodyne data and fill $H$ with independent fair bits. The number of products depends on the parameters, partition and accuracies only.

Analyze the joint distribution of the pilot data on $H$ and the threshold bits on its complement. The true mixed experiment uses these same modes for the two measurements. Its pilot marginal given $U$ agrees with our initial draw. All remaining expectations in the chain rule for $D(\mathrm{true}\|\mathrm{generated})$ use **true** histories. For each block the conditional divergence to the generated product is the sum of two terms:
* The sum over sites of the conditional one-bit divergences to the generated marginals.
* The total correlation of the block given the true history, i.e. the divergence of the true joint conditional to the product of its own conditional marginals.

For the first term compare to the exact one-site conditional $P_i$ clipped to the same interval. Clipping it costs at most $-\log(1-\gamma)$ in binary divergence by convexity in $P_i$ on each of the two clipped intervals. Changing the clipped probability to $\widehat P_i$ costs at most $\gamma^{-1}$ times their absolute difference, by the derivative bound on either log. By (2)–(3) of iteration.md the limsup of the mean difference can be made arbitrarily small at each of the finitely many fractions, for fixed $\gamma$.

For the second term compare to the product thermal reference with no-click probability $d_m$. The mean total correlation is the mean block divergence to this reference minus the sum of the mean one-bit divergences to it. Thus by the chain rule and the limit in [entropy.md](entropy.md), its limit divided by $m$ is
\[
           F(f_j,g)-F(f_{j-1},g)
                       -(f_j-f_{j-1}) F_f(f_{j-1},g).            \tag{2}
\]
At positive left endpoints the derivative follows from the grid secants and [optimal.md](optimal.md). For a zero left endpoint the one-bit conditional is given by the Gaussian projection lemma at positive $g$ as in iteration.md. Its mean divergence tends to $\phi(K'(g))=F_f(0,g)$ by the uniform sphere representation of the mean vector, giving the same conclusion. Alternatively one can just upper bound the first difference in (2) by the first block fraction times a uniform one-bit bound. At the final endpoint only the value of $F$ is needed. Summing (2) gives at most the mesh times the variation of $F_f$ in this interval by convexity. The derivative lies between zero and $\max(\log(1/d),\log(1/(1-d)))$.

Discarding the pilots can only decrease relative entropy. The resulting target marginal is exactly the restriction of the full click law to the complement of $H$, by summing out a complete measurement on $H$. Finally the last fair bits add at most $|H|\log 2$ conditional divergence by the chain rule. Choosing $g$, mesh, $\gamma$ and then prediction errors sufficiently small gives (1). Markov also gives the same type of rate guarantee for any desired fixed Haar failure probability by decreasing the target in the mean bound.

## 2. Precision

A convenient way to implement the joint comparison without any TV approximation of a continuous law by a discrete one is to retain a common latent Gaussian input in the analysis only. Under the target generate that input as in the proposal, and sample the remaining outcomes from the true conditional given its projected pilots. This reproduces the target mixed experiment after marginalizing the unused latent variables. Under the actual generator use rounded values derived from the same input in the coupling. Finite random bits for each real Gaussian coordinate can, for instance, be the leading bits of the uniform variable in its quantile representation.

Here are details for a polynomial implementation. For $m$ large, clip each independent standard real normal to $[-m,m]$. The inverse cdf after this clipping has Lipschitz constant at most $\sqrt{2\pi}\exp(m^2/2)$. Use $m^3$ uniform bits per coordinate, taking the midpoint of the indicated cell. Compute the clipped inverse cdf to error $2^{-m}$ by bisection on the interval. Values of the cdf to absolute error $2^{-m^3}$ suffice. If its comparison to the midpoint is inconclusive within twice this error, return the tested coordinate by the Lipschitz bound. For example integrate the Taylor polynomial of $e^{-x^2/2}$ to degree $O(m^4)$ in $x^2$ on $[-m,m]$, with error bounded by the next absolute term by Taylor's theorem, and use the ordinary arctangent series at $1/5$ and $1/239$ for $\pi=16\arctan(1/5)-4\arctan(1/239)$ with bisection for its square root. These elementary rational operations have polynomial bit cost. The exceptional event of any clipped normal has probability smaller than every inverse power. The finite arrays and coefficients can use $m$ bits after the point and polynomially many before it as in iteration.md. The exponentials in the output formula may be set to zero for arguments below $-m$, and otherwise evaluated by Taylor with polynomial order and extra guard bits as above. Final bit probabilities can be rounded to dyadics to $o(1)$ uniformly, always staying in $[\gamma/2,1-\gamma/2]$ for large sizes.

Couple generator and target histories as in the relative entropy chain rule above. There is an $o(1)$ perturbation per-site in the generated probabilities on the good Gaussian event by polynomial sensitivity at the fixed depth and cdf accuracy. On exceptional inputs use the uniform bound on the clipped logarithms. This proves (1) with precision included. All tolerances can have slack. For finitely many small sizes any bounded-log-loss rule suffices for the asymptotic assertion.


## 3. What this estimate permits

The construction has a nonzero final fraction $g$ of independent fair bits. For $\beta>1$ its TV error tends to one even when the rate in (1) is arbitrarily small. Indeed under the true law
\[
    \frac1m\log\frac{P_U(S_H\mid S_{H^c})}{2^{-|H|}}
     \longrightarrow g(\log 2-H_{\rm b}(p))+
                         \mathcal I(1)-\mathcal I(1-g)>0
\]
in probability, by (4) of entropy.md on the full law and on $H^c$ with the product thermal reference. Here $H_{\rm b}$ is binary entropy. Strict positivity follows from the derivative formula of optimal.md. For each fixed circuit and first output $S_{H^c}$, the last-bit fair law puts exponentially small probability on exceeding half this positive limit by Markov applied to the ratio. On conditioning events of zero probability use any normalized conditional version. This proves separation jointly and hence in Haar probability. In particular (1) alone does not establish the requested accuracy.

As a proposal guarantee, for every $\eta>0$ and every fixed error tolerance, one can choose the generator so a list of $\exp(\eta m)$ such circuit-dependent proposals suffices for arbitrarily accurate **selection with an unrestricted likelihood oracle** at large size. For (1) with sufficiently small $\epsilon$, the true probability of $\log(P_U/Q_U)>\eta m/2$ is bounded by $(\epsilon m+1/e)/(\eta m/2)$ asymptotically, using the negative-part bound for log density. Apply clipped rejection and a timeout as in entropy.md, and Markov over the circuit. This oracle conclusion is only about proposal counts. The marginal probabilities $Q_U(S)$ involve a latent integral, and the target probabilities also require an evaluation method.

