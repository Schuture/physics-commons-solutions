# Local mixing for every network at bounded squeezing

**Proved analytically.** The full click law, on any network in the question, is the stationary measure of a reversible discrete chain with relaxation time $O_r(m)$. It needs just a neighborhood of $m+1$ whole-mask probabilities per step. A lazy Metropolis implementation with only two probability lookups per step has relaxation time $O_r(m^2)$. Both can start deterministically at the empty mask and mix in polynomial time, including when some masks have zero probability. This is a **reduction to local evaluations**. The proof for Haar interferometers in [theorem.md](theorem.md) supplies a sufficient average guarantee for them.

The argument applies to arbitrary input squeezings bounded above by $r$ and any predetermined subset of observed modes. It uses a gap in Fock space, a uniform bound on energy even conditioned on extremely rare masks, and an auxiliary randomized change of one bit. For context, [Crosson and Bowen, Theorem 1](https://arxiv.org/pdf/1703.10133) use the ground-state gap to bound a boundary measure. [Bravyi et al., Eq. (14)](https://arxiv.org/pdf/2112.08499) give a qubit Metropolis bound involving an edge sensitivity, and [Bravyi et al., Theorems 1–2](https://arxiv.org/pdf/2207.07044) give a continuous-time chain based on amplitude ratios with a condition on initialization. Here the outcomes are coarse projections of an infinite-dimensional system. The chain works directly with probabilities and the proof requires no lower bound on ratios along edges.

## 1. Energy after an arbitrary click record

Write $\psi$ for the pure output state and $N$ for total photon number. We claim for all records $s$ of positive probability,
\[
        \mathbb E_\psi[N\mid s]\le C_r m.                         \tag{1}
\]
In fact $\Pr(N>Lm\mid s)\le e^{-c_r m}$ for sufficiently large $L=L_r$.

First project to vacuum in the required modes. The normalized state $\psi_0$ on all other modes is a pure squeezed vacuum with a pair matrix compressed to those modes, since projection deletes all other monomials in the creation polynomial. Its Takagi amplitudes are still bounded by $\tanh r$. Suppose the set $D$ of sites required to click has size $l$. Apply one annihilation at each site in $D$, then normalize:
\[
                 \Phi=\frac{\prod_{i\in D}a_i\,\psi_0}
                                  {\|\prod_{i\in D}a_i\,\psi_0\|}.
\]
The norm is finite and nonzero. The occupation law of $\Phi$, with one photon added back on each of these sites, is the law given the record biased by $W=\prod_{i\in D}n_i$. This follows directly on monomials. On the record $1\le W\le(N/l)^l$ if $l>0$, with $W=1$ otherwise.

In the oscillator basis in which $\psi_0$ is vacuum, $\Phi$ has support through number $l$, since each physical annihilation changes number in that basis by one in either direction. In this basis the physical $N$ maps support through $j$ into support through $j+2$ and its norm on vectors with support through $j$ is at most $C_0(j+m)$ for a constant depending only on $r$. Indeed on such vectors its quadratic form is the sum of squared norms of physical annihilations, at most $e^{2r}(2j+m)$ times the squared norm by the Bogoliubov linear transformation. Apply this form bound on support through $j+2$ to bound the operator norm of the compression, using positivity. This proves the assertion with, for example, $C_0=8e^{2r}$. Therefore
\[
              \mathbb E_{\rm biased} N^{2m}
                        =\|(N+l)^m\Phi\|^2\le (C_1 m)^{2m}
\]
with $C_1=5C_0+1$ by iteration. Thus the biased probability at $N\le 2C_1m$ is at least $1/2$. There $W\le e^{2C_1m}$, by $\log x\le x$. To undo the bias divide by $W$ and normalize at cost at most $2e^{2C_1m}$. Consequently at $t\ge 2C_1$,
\[
              \Pr(N>tm\mid s)\le 2e^{2C_1m}(C_1/t)^{2m}.
\]
Taking $L$ large and integrating the tail proves (1). The nonsharp constants here can all be replaced by larger fixed rational bounds.

## 2. An inequality on neighborhoods

Let $\pi_s$ be the click probabilities. Denote the corresponding measurement projectors by $P_s$ and put $\psi_s=P_s\psi$. If there are fewer than $m$ measured sites, use the same $m$ as in (1) for the bounds. For $s\sim t$ let the strings differ by exactly one measured bit. For any real $f$ and **arbitrary** real values $x_t$,
\[
   \operatorname{Var}_\pi f\le C
       \sum_t\left[m\pi_t(f(t)-x_t)^2+
                         \sum_{s\sim t}\pi_s(f(s)-x_t)^2\right], \tag{2}
\]
with $C$ depending only on $r$.

To prove it, use a complete family of canonical annihilators $b$ with common vacuum $\psi$. Their coefficient map from the column $(a,a^\dagger)$ has operator norm at most $e^r$ by the passive and squeezing transformations. Write $F=\sum_s f(s)P_s$. The number gap gives
\[
 \operatorname{Var}_\pi f\le\sum_i\|b_i F\psi\|^2
             =\sum_t\sum_i\|P_t b_i(F-x_t)\psi\|^2 .
\]
For each $t$ replace the $b_i$ by all $a_i,a_i^\dagger$ at squared cost at most $e^{2r}$. For each of these operators, contributions from distinct $s$ remain orthogonal after $P_t$, since a single creation or annihilation is injective on its nonzero occupation images. For $s=t$ their summed squared norm is bounded by
\[
           \langle\psi_t|(2N+m)|\psi_t\rangle\le (2C_r+1)m\pi_t
\]
by (1). For any $s\sim t$ just the transition $0\leftrightarrow1$ on their differing site contributes, with squared norm at most $\pi_s$. No other sites or states contribute to this pair. This proves (2). The subtraction of a different constant on **each resulting record** uses $b_i\psi=0$ before applying the coefficient bound. It avoids dividing by a potentially very small probability in the estimate.

## 3. Two explicit chains

Let $M\le m$ be the number of observed bits. At $s$ choose an auxiliary $t$ equal to $s$ with probability $m/(m+M)$ and each one-bit neighbor with probability $1/(m+M)$. Then draw a new $s'$ given $t$ with weights $m\pi_t$ at $t$ and $\pi_{s'}$ at its neighbors. Call this chain $K$. Any auxiliary value proposed from the support has a positive normalizer. Off the support one may complete any zero-normalizer rule arbitrarily.

In stationarity the second draw is exactly the conditional law of the first mask given $t$. Thus $K$ is reversible and positive semidefinite, since $\langle f,K f\rangle_\pi$ is the squared norm of this conditional expectation. Its Dirichlet form is $\mathbb E\operatorname{Var}(f(s)\mid t)$. Taking the minimizing $x_t$ in (2) gives
\[
                    \operatorname{gap}(K)\ge \frac{1}{2 C m}.    \tag{3}
\]
This order is optimal as a uniform bound. For example take identical nonzero squeezings and an identity network, so the bits are independent with a fixed nondegenerate probability. A fixed bit can change only in the first or second draw involving a flip there, of total probability at most $2/(m+M)$ by reversibility. Its variance is constant. This gives an upper bound of order $1/m$.

For the alternative Metropolis chain $K'$ use symmetric proposal mass $1/(4m)$ at each distance-one neighbor and $1/(4m^2)$ at each distance-two neighbor, padding with a hold. Accept moves to $t$ with probability $\min(1,\pi_t/\pi_s)$. This is lazy. In (2) the minimizing variance at each center $t$ expands as a sum over unordered pairs in its neighborhood including the center, with conductance $w_s w_{s'}/\sum w$ using the indicated weights. For a distance-one pair the two possible centers are the endpoints. Their combined conductance is at most $2m\min(\pi_s,\pi_{s'})$. For distance two the centers are the two intermediate strings and the combined conductance is at most $2\min(\pi_s,\pi_{s'})$. Thus
\[
                   \operatorname{gap}(K')\ge\frac{1}{8 C m^2}.  \tag{4}
\]
Both inequalities concern the positive support and imply irreducibility there. For the degenerate one-point law take the conclusions to hold trivially. If one restricts moves to just a single bit, even connectivity can fail. Oppositely phased single-mode squeezers mixed at a balanced splitter form a two-mode squeezed state with pair polynomial proportional to $a_1^\dagger a_2^\dagger$ and positive support only $00,11$. The phases are allowed through the passive network.

The empty record has probability at least $(\cosh r)^{-m}$ by the all-vacuum term. From (3) or (4), $O_r(m(m+\log(1/\epsilon)))$ steps of $K$ or $O_r(m^2(m+\log(1/\epsilon)))$ steps of $K'$ suffice for TV error $\epsilon$ from empty. Indeed the nonconstant part of the density contracts in $L^2(\pi)$ by at most one minus the gap per step, and its initial norm is at most $\pi_\varnothing^{-1/2}$. For these bounds only relative weights in the specified neighborhoods are needed.

In particular **uniform** polynomial-factor estimates of the whole-mask probabilities suffice for rapid mixing to their normalized law. Suppose a fixed nonnegative evaluator $w$ has
\[
                   B_0^{-1}\pi_s\le w_s\le B_0\pi_s
\]
after any common rescaling, with $B_0\ge1$. The possibly modified zero-support entries must still be zero. The inverse gap bounds for the corresponding chains increase by at most $B_0^2$. Indeed both Dirichlet forms before normalization are monotone and homogeneous in the weights, by minimized sums of squares for $K$ and by the minimum for $K'$. The unnormalized variance is also such a minimum. The empty-mass lower bound loses at most $B_0^2$. Thus if $B_0$ is polynomial and the normalized law has small TV error, it can be sampled efficiently given a polynomial evaluator. For a relative error at most $\epsilon$ in every unnormalized probability the TV error of its normalization is at most $\epsilon$, by the triangle inequality before and after normalization. The following average criterion avoids any worst-case evaluation guarantee.


## 4. A sufficient mean accuracy on actual masks

The goal of this criterion is to use an estimator that works only **on average** at each point on a path. Use the original $k$ identical squeezers and parametrize by $a=\tanh r$. Take
\[
          q=\lceil 10\log(m+2)\rceil,\qquad
          J=\lceil\sqrt{mq}\rceil,\qquad a_i=i a/J,\quad 0\le i\le J.
\]
For each $i\ge1$ let $K_i$ be the chain $K$ at $a_i$ and $\pi_i$ its law. A local oracle, given the interferometer, $a_i$, and the auxiliary $t$, draws from a distribution $\widehat p_i(\cdot\mid t)$ on $t$ and its neighbors. Denote the correct second-draw law by $p_i(\cdot\mid t)$. Assume the same rule with fresh independent coins at every call. Define its errors by
\[
 \begin{split}
  e_i&=\mathbb E_U\mathbb E_{s\sim\pi_i,\ t\mid s}
              \mathfrak h^2\big(p_i(\cdot\mid t),\widehat p_i(\cdot\mid t)\big),
       \qquad \mathfrak h^2(p,v)=\sum_s(\sqrt{p_s}-\sqrt{v_s})^2,\\
  \bar e&=J^{-1}\sum_{i=1}^J e_i .
 \end{split}
\]
If the oracle is polynomial time and
\[
                      m^{3/2}\log^{3/2}(m+2)\,\bar e=o(1),        \tag{5}
\]
then a polynomial sampler achieves vanishing Haar mean TV. The reduction needs no knowledge of any mask normalizers. A sufficient condition on **unnormalized** estimates $w_i(U,s)$ in place of the oracle is (5) with $e_i$ replaced by
\[
                    \mathbb E_U\sum_s
                         (\sqrt{w_i(U,s)}-\sqrt{\pi_i(s)})^2,     \tag{6}
\]
allowing arbitrary positive common scalings of the estimates first. This also suffices with the larger $L^1$ errors. To see (6), form the conditional from the local weights. For two nonnegative vectors $a,b$,
\[
    \|a\|^2\left\|a/\|a\|-b/\|b\|\right\|^2\le 4\|a-b\|^2
\]
with arbitrary unit fallback at zero. Apply to square roots of the two joint mass vectors on each fiber of $t$ and sum. Randomized evaluations with mean bound (6) also suffice by convexity of squared Hellinger distance in the simulated law, taking a fresh weight estimate on each of the $M+1$ masks. There is no charge for the number of neighbors in the error since summing the joint mass over $t$ returns $\pi_i$.

Here is the reduction. From empty, run $L=\lceil C' m\log(m+2)\rceil$ steps at each $i$ in turn, using the oracle in the second draw. We analyze the ideal process first. For **each network**, the density of $\pi_{i-1}$ against $\pi_i$ has $L^q(\pi_i)$ norm bounded by a constant. In fact the conditional mask at fixed total is independent of squeezing. By conditional Jensen it suffices to check the total. Its exact power moment is
\[
 \left[\frac{(1-b^2)^q(1-c^2)^{1-q}}
                   {1-c^2(b/c)^{2q}}\right]^{k/2},\qquad
                       b=a_{i-1},\quad c=a_i>0.
\]
This follows from the pair-count negative-binomial law and holds also for $b=0$. The log bracket vanishes with first derivative zero at $b=c$, and its second derivative in $b$ is bounded in absolute value by $C_r q^2$ on $[0,c]$, by direct differentiation using $c\le a<1$. Thus its contribution to the log of the norm is $O_r(m q/J^2)=O_r(1)$.

In any stage starting exactly at $\pi_{i-1}$ this density bound persists under ideal transitions, by stationarity and Jensen. Its final law is within $(m+2)^{-10}$ of $\pi_i$ by (3) and $L^2$ contraction for sufficiently large $C'$. In the actual ideal path, which starts at $\pi_0$ and only carries forward the last mask, at each step the current marginal is within $J(m+2)^{-10}$ of that stage's law with exact initialization. This follows by telescoping and TV contraction. In particular its last marginal is within this bound of $\pi_J$.

At a given step in stage $i$, evaluated along the **ideal** path, the expected squared Hellinger error in the oracle is at most
\[
                 C_r e_i^{1-1/q}+O(J(m+2)^{-10}).                \tag{7}
\]
Use the preceding marginal comparison, then Hölder against the exact stage density on $(U,s,t)$ and the bound two on the squared error. To accumulate the errors without losing a log factor, we give the elementary path estimate below.

For two processes with the same initial law and possibly different successive conditional kernels, let $E$ be the sum, under the first process, of the expected squared Hellinger distances of those kernels. Then their path TV distance is at most $C(\sqrt E+E)$. For a proof, on first-process histories let $L_j$ be the likelihood ratio of the second path through step $j$ to the first, computed along paths of positive first mass. Write $Y_j=\sqrt{L_j}$, initially one. Conditional on the past,
\[
   \mathbb E_1[Y_{j+1}-Y_j\mid\text{past}]
                    =-\tfrac12 Y_j h_j^2,\qquad
   \mathbb E_1[(Y_{j+1}-Y_j)^2\mid\text{past}]
                    \le Y_j^2 h_j^2 ,
\]
with $h_j^2$ the local squared Hellinger distance. These hold even with new support, by summing the square root products, and $Y$ stays zero if the ratio vanishes. Stop $Y$ the first time it exceeds two. The stopped predictable decrease has expected sum at most $E$ and the stopped martingale part has second moment at most $4E$ by summing conditional variances. Thus at the time horizon the stopped value has mean absolute difference from one at most $2\sqrt E+E$, also bounding the probability of stopping. TV equals $\mathbb E_1(1-L_{\rm final})_+$, bounded by that stopping probability plus twice the stopped mean absolute difference. This proves the estimate. Apply it with the same Haar $U$ included initially, keeping the auxiliary choices in the path.

Summing (7) gives at most $C_r J L\bar e^{1-1/q}+o(1)$ by concavity. Since $(J L)^{1/q}=O(1)$, (5) suffices. Generating the small discrete auxiliary laws to $O((m+2)^{-10})$ TV per step by dyadic rounding costs polynomially many bits and adds $o(1)$. The path analysis also allows numerical error in the local oracle as long as its implemented mean errors obey (5). The assumed local estimator is responsible for finite-precision evaluation using the supplied network. For clarity on sizes, this is an asymptotic criterion. A finite guarantee requires a bound on the averaged errors, a finite test or an eventual cutoff for using the finite fallback, as in the separate sampler proof. For fixed parameters the later [growth argument](growth.md) needs only estimates at those same parameters.

