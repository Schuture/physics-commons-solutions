# 69. Fluctuations of the attenuation and rare high transmission

**Proved.** Use the models and hypotheses of Section 59.1, including the lower bound on $k/p$ for host leads. Write $X_n=-\log|t_n|$ as in (56.5). This chapter treats lengths much larger than the attenuation length. In particular it addresses a possible ambiguity in comparing the means and error bars of finite-length log-loss simulations to the infinite-length exponent.

* At fixed sufficiently small $\epsilon>0$, there is a variance rate $\sigma^2>0$ with
$$
   |\mathbb E X_n-n\gamma|\le C,\qquad
   \frac{\operatorname{Var}X_n}{n}\longrightarrow\sigma^2,\qquad
   \frac{X_n-n\gamma}{\sigma\sqrt n}
            \ \Longrightarrow\ \mathcal N(0,1)
                              \quad(n\to\infty).
                                                               \tag{69.1}
$$
* We have $\sigma^2/\gamma\to1$ as $\epsilon\to0$. In **every** joint limit $\epsilon\to0$, $n\gamma\to\infty$,
$$
 \frac{\operatorname{Var}X_n}{n\gamma}\longrightarrow 1,\qquad
 \frac{X_n-n\gamma}{\sqrt{n\gamma}}
          \ \Longrightarrow\ \mathcal N(0,1).
                                                               \tag{69.2}
$$
  The centering uses the actual exponent. Replacing it by its leading approximation at unrestricted lengths could give a large bias.
* In the same joint limit, for $0\le a<b\le\infty$ and $a<\infty$,
$$
 -\frac1{n\gamma}\log\mathbb P\{a<X_n/(n\gamma)<b\}
          \longrightarrow
           \inf_{a\le x\le b}\frac{(x-1)^2}{2}.
                                                               \tag{69.3}
$$
  Endpoints can be included. In particular the rare-sample formula is a statement about log probabilities at the indicated speed. It gives no relative error estimate for the probability of an event with a shrinking interval.

**Context.** For $T=|t|^2$, the variance-to-mean ratio in (69.2) is $\operatorname{Var}(\log T)/(-\mathbb E\log T)\to2$, the familiar single-parameter prediction. Compare Izrailev, Krokhin and Makarov, [equations (2.61), (2.65b)](https://arxiv.org/pdf/1110.1762). A special difficulty here is that the transfer across an arbitrary cut is statistically dependent on the disorder both ahead of and behind that cut.

## 69.1 Tilt at varying lengths

Take the $B_j$ of D1 of Section 4D on the line, and the **adapted** normalized transfers of Section 7.1 for stacks, dropping all lead and additional exterior changes. Put $T_{j,i}=B_{j-1}\cdots B_i$, writing $B$ for either family. Each step is within $C\epsilon$ of a common rotation and has uniform rapid locality at that scale. Uniformly in $n$,
$$
      |X_n-\log\|T_{n,0}\||\le C .
$$
This follows from (3.2) and the bounded end multipliers in Section 59.3 and Section 7.1. Put $Y_n=\log\|T_{n,0} v(t)\|$ for an independent uniform input angle. The difference $\log\|T_{n,0}\|-Y_n$ is bounded in every finite $L^r$ uniformly in $n,\epsilon$, by the projection onto a most expanded singular direction.

For each fixed real $s$, positive **or negative**, we have
$$
       \log\mathbb E e^{-sY_n}
         =(-s+s^2/2)n\gamma+o(1+n\epsilon^2)
                \qquad(\epsilon\to0)
                                                               \tag{69.4}
$$
uniformly over $n\ge1$. To see this, the adapted calculation (58.1) works for any bounded real $s$. All Taylor bounds there are uniform for $s$ in a compact set. Here are explicit controls on the length errors. Write $l=\lceil\epsilon^{-1/8}\rceil$. Discarding the first $2l$ indices costs $O(\epsilon l)$ in the **total** log. In the moment recursion of (58.2) on the remaining indices, sum and divide by $n$ using the endpoint term $O(1/n)$ before dividing by $1-r^m$. The resulting moment bound with normalization $1/n$ is $O(\epsilon l+1/(n\epsilon))$, and shifting endpoints by at most $l$ adds $O(l/n)$. Use these bounds in (58.2) and (58.3). Terms with a remote angle averaged over time cost at most a further factor $l$ from the lag sum. Thus besides the $o(n\epsilon^2)$ terms the total error is bounded by $C(\epsilon l+\epsilon^2 l^2)$. Shorter words with $n<2l$ satisfy the conclusion immediately. This proves the estimate for the adapted products by (58.4).

For the line, use the two comparisons of Section 58.2. They work for signed bounded $s$ since (D7) for a stretch weight uses only $|s|$. The log cost $O(n\epsilon^6)$ fits (69.4). The endpoint matrices going from the surrogate to the adapted normalization are uniformly $1+o(1)$ by D2 and Section 4.3. They change the **integrated** moment by factors $1+o(1)$ pointwise in the sample. For a left multiplier use its two norm bounds, and for a right multiplier use transpose invariance of the angular integral, valid for any $s$ by singular values. Words shorter than the comparison block length cost $O(\epsilon\lceil\epsilon^{-2/3}\rceil)=o(1)$ directly. This proves (69.4).

For every $s<1$ the angular integral is comparable by constants depending on $s$ to $\|T\|^{-s}$ by (56.6) for $s\ge0$, or by projection and the trivial upper bound for $s<0$. Hence in the joint limit with $H=n\gamma\to\infty$, for real $t$,
$$
  H^{-1}\log\mathbb E e^{tX_n}\longrightarrow
  \Phi(t)=
     \begin{cases}
       t+t^2/2 & t>-1,\\
       -1/2 & t\le-1 .
     \end{cases}                                               \tag{69.5}
$$
At and below $-1$ use monotonicity with $X_n\ge0$ and convex extrapolation from $-1+2h,-1+h$, then send $h\downarrow0$. This works even when $\log n$ is not negligible compared with $H$.

For (69.3) bound an interval below 1 from above in probability by the exponential Markov inequality with $t=b-1<0$, and one above 1 with $t=a-1>0$. If the closure contains 1 use probability at most 1. In the other direction take $x>0$ in the open interval and tilt the probability law by $e^{(x-1)X_n}$ normalized by its mean. In this law $X_n/H$ concentrates at $x$. Indeed apply (69.5) at $t=x-1$ and $t\pm h$ for sufficiently small $h>0$ to obtain exponential bounds on both deviations of any fixed positive size $\delta$, since $\Phi'(t)=x$. Undoing the tilt on the $\delta$-neighborhood inside the interval gives an upper bound on the limiting negative log rate of $t x-\Phi(t)+|t|\delta$. Send $\delta$ to zero then optimize over $x$. This proves (69.3). The central limit at these unrestricted lengths requires more than (69.4).

## 69.2 Forgetting an input angle uniformly in the small parameter

Put $m=\lceil\epsilon^{-2}\rceil$. We need two estimates. The first follows from (69.4) at negative parameters and projection onto an expanding direction:
$$
      \mathbb E\|T_{i+h,i}\|^r\le C_r,\qquad
                    0\le h\le m,\quad r>0 .
                                                               \tag{69.6}
$$
For the second, start with a deterministic unit vector $v$ at $i$, let $v_j=T_{j,i}v/\|T_{j,i}v\|$ and take any $i\le j\le k$. Then
$$
        \mathbb E\|T_{k,j}v_j\|^{-q}\le C e^{-c\epsilon^2(k-j)}
                   \qquad\text{for some fixed }q>0 .
                                                               \tag{69.7}
$$
All constants in (69.6)–(69.7) are uniform for small $\epsilon$. For the adapted stack this is Section 7.3 conditioned on the past at $j$. We explain why the two-sided dependence on the line does not spoil (69.7). In particular, simply conjugating by a random bounded matrix at the entrance to this segment would leave a dependence problem for a fixed vector.

Use $L=\lceil\epsilon^{-2/3}\rceil$ as in D3. A final segment shorter than $L$ needs only the deterministic bound. An initial segment $[i,j)$ shorter than $L$ can be absorbed by bounding its stretch above by 2 and applying the case starting at $i$ to the entire word. Otherwise split at $j$, with blocks as in D3 in each nonempty segment. In (D6) use the fixed initial angle and no terminal angle correction. Use weight 1 in the first segment and weight $\exp(-q\sum g_i)$ in the second, with $g_i$ indexed by blocks as in D3. If both segments are present, apply the upper cutting comparison of Section 57.1. Its proof works with these weights since only their bounded exponents enter (D7). This costs a uniform constant, enlarges the independent half-separation intervals by (57.2), of **bounded total enlargement**, and leaves a last segment with independent interior inputs and arbitrary fixed exterior inputs, to which a bound for any fixed starting angle will apply. Without a cut, condition on the exterior directly.

In the last segment, of length $h=k-j$, use the first comparison of D3 **with one change**. Replace the matrices by $\widetilde B$ there but at the first step multiply additionally on the **right** by $C_n(\mathcal T^j x)^{-1}$ of D2, with $n=\lfloor\epsilon^{-1/8}\rfloor$ as in that construction. This cancels exactly the entrance factor to the adapted product. We claim the upper comparison costs at most $C\exp(C h\epsilon^6)$, with additional interval enlargements bounded by
$$
            \epsilon^6+C L^{-1}(1+d/L)^{-4}                    \tag{69.8}
$$
per label, where $d$ is distance from the first site of this segment. Indeed the extra multiplier is $1+O(\epsilon)$ in value and has first derivative sum $O(\epsilon)$ with rapid tails, by the successive differences in D2. Its second derivative sum is $O(\epsilon)$ there as well. The change it introduces in the first lift, log stretch and derivative row in sum norm is $O(\epsilon)$, with rapid decrease of derivative entries in the block distance. It preserves (D5), and the rapid inverse bounds of D3 by the same series proof. More explicitly, for the extra first derivative tails, differentiate the successive differences up to half the distance, using D1 on each factor, and sum the rapid tails of the differences beyond that cutoff. Thus the required shift bound for the extra change is $C L^{-1}(1+d/L)^{-4}$ by the inverse bounds, taking the constant large enough to include strict slack. The direct change of the other blocks is still smaller than every power of $\epsilon$ per block. These estimates also apply along interpolation of the lifts.

In (D7), for the perturbations smaller than every power use the same argument as D3. For the additional, decaying shifts, the total changes of the derivative array and the log weights are $O(\epsilon)$ by the scaled derivative estimates of Section 57.1, since the shifts sum to $O(1/L)$ over blocks. For the extra multiplier in the first block one can simply bound the whole direct perturbation at the new labels by $O(\epsilon)$. This proves the claim including the density normalization cost of (69.8).

After this substitution the outgoing norm differs from the adapted product norm **on the prescribed input vector** by bounded factors, since only the exit factor remains. A further constant mean conjugation changes the initial vector deterministically with bounded norm ratios. With the original iid intervals the estimate of Section 7.3 for the adapted steps applies uniformly over pasts by D2. To handle nonidentically enlarged intervals, independently at each site draw from the original uniform distribution with probability equal to the old length divided by the new one, and otherwise draw from the excess. The sum of the exceptional probabilities is at most $C(1+h\epsilon^6)$ by (57.2), (69.8). Conditional on the exception pattern, use Section 7.3 successively on the intervening runs given their pasts, with a bounded cost for each exceptional step, by the uniform matrix bounds. Thus the added factor is at most $C_0^{1+N}$ for $N$ exceptions, with $C_0$ fixed. Its average is $\le C_0\exp((C_0-1)\mathbb E N)$ by independence. Absorb all factors $\exp(C h\epsilon^6)$ into the exponential in (69.7). The use of a uniform bound conditional on the previous past in this argument is only for the adapted process. This completes the proof of (69.7).

## 69.3 Local blocks of the stationary log stretch

On real directions use distance $\Delta(u,v)=|\det(u,v)|$ for unit representatives. It is the operator norm of the difference of the rank-one orthogonal projections. For a common product this distance is divided by the product of the two stretches. By (69.7) and Cauchy–Schwarz, two rays started at arbitrary earlier times with deterministic input directions, and then followed in the same sample for $h$ common steps, have expected $\Delta^\alpha\le C e^{-c\epsilon^2 h}$, with $\alpha=\min(1,q/2)$, reducing $q$ if needed. Thus starting at times tending to $-\infty$ gives stationary random directions $u_j$ at every $j$, by completeness in probability and the recursion. They satisfy (69.7) by passage to the limit. The same comparison holds with a deterministic or independent start at one end of the common steps.

Here is a version allowing *different* samples. With two stationary trajectories and one-step matrices $B_i,\widehat B_i$, write $\rho_{k,j}=\|T_{k,j}u_j\|$, and use hats for the other record. For $h\ge1$,
$$
 \Delta(u_k,\widehat u_k)\le
   \frac1{\rho_{k,k-h}\widehat\rho_{k,k-h}}
      + C\sum_{j=k-h}^{k-1}
          \frac{\|B_j-\widehat B_j\|}{\rho_{k,j}\widehat\rho_{k,j}} .
                                                               \tag{69.9}
$$
Indeed in the numerator at one step use $\det B_j=1$, bounding the remaining term in the determinant by $\|B_j\|\|\widehat B_j-B_j\|$. Divide by the two one-step stretches and iterate. There is no independence assumption in (69.9). When the two input records each have the prescribed law and agree within distance $2h$ of $k$, uniform rapid locality bounds each numerator in the sum by $C_s\epsilon h^{-s}$. Raise (69.9) to $\alpha$ and take expectations using (69.7) on both records. For $h=Rm$ with integral $R\ge1$ this gives, for every $b>0$,
$$
        \mathbb E\Delta(u_k,\widehat u_k)^\alpha
            \le C e^{-cR}+C_s\epsilon^{\alpha-2}(Rm)^{-s\alpha}
            \le C_b R^{-b},                                    \tag{69.10}
$$
by increasing $s$. The use of the two **actual** stretching factors in (69.9) avoids differentiating the direction through a long trajectory of intermediate samples.

Let $Z_j$ be the log stretch on the $j$th length-$m$ block along the stationary ray, starting with $u_{jm}$. Use the full independent input records in consecutive blocks of $m$ as the independent variables. For every finite $r\ge1$,
$$
 \|Z_j\|_{L^r}\le C_r,\qquad
 \|Z_j-\mathbb E(Z_j\mid\text{blocks within }R\text{ of }j)\|_{L^r}
                    \le C_{b,r}(1+R)^{-b}\qquad(b>0).
                                                               \tag{69.11}
$$
To see this, $|Z_j|$ is bounded by the log norm of its product, so (69.6) suffices for the first assertion. For the second, resample the outside independently, then condition. With a fixed product $T$, changing the input direction changes the log stretch by at most $C\|T\|^2\Delta$ by the largest and smallest singular values. Use (69.10) with distance rounded down to half the common range, boundedness of $\Delta$ and Hölder with (69.6). For the product change, the norm of the difference of the two products on the block has $L^{2r}$ bound $C_{s,r}m\epsilon(Rm)^{-s}$ for $R\ge2$, by the ordinary telescoping sum with (69.6) for the subproducts of each record. To pass to log stretch multiply by at most the larger operator norm, using the least singular value again. This proves (69.11).

For a deterministic or independent angle at zero, the $L^r$ norm of the error in each successive block log stretch from using that start in place of the stationary angle is at most $C_r e^{-c_r j}$, by the common-matrix direction comparison above and (69.6). This also works for a shorter last block. Thus
$$
    \left\|Y_n-\sum_{j=0}^{\lfloor n/m\rfloor-1} Z_j\right\|_{L^r}
       +\left\|X_n-\sum_{j=0}^{\lfloor n/m\rfloor-1} Z_j\right\|_{L^r}
                    \le C_r .                                   \tag{69.12}
$$
Here we include the whole shorter last block in the error by (69.6) and use the independent uniform angle for $Y_n$. Taking expectations at multiples of $m$ and sending the number of blocks to infinity gives $\mathbb E Z_0=m\gamma$ by (3.1). This proves the mean bound in (69.1).

## 69.4 Variance and the Gaussian limit

Let $v_\epsilon=\sum_{j\in\mathbb Z}\operatorname{Cov}(Z_0,Z_j)$. The covariances decay faster than every power uniformly by (69.11) with nonoverlapping truncations. Hence the variance of a sum of $B$ consecutive blocks is $Bv_\epsilon+O(1)$ uniformly, and the variance of any sum on $d$ distinct indices is at most $Cd$. By (69.12),
$$
 \left|\operatorname{Var}X_{Bm}/B-v_\epsilon\right|
 +\left|\operatorname{Var}Y_{Bm}/B-v_\epsilon\right|
                    \le C B^{-1/2}.
$$
The same bound holds for words with an additional partial block by (69.12). For fixed integer $B$ and $\epsilon\to0$ we have
$\operatorname{Var}Y_{Bm}=B m\gamma+o(1)$ by (69.4). For instance, on any subsequence with $m\gamma$ converging, the exponential moments in (69.4) at fixed positive and negative parameters bound the first three derivatives of the log moment generating function uniformly in a smaller neighborhood of zero. Use the central second difference and then send its spacing to zero. Thus $v_\epsilon-m\gamma=o(1)$ by sending $B\to\infty$ last, and $m\gamma$ stays bounded above and away from zero. This proves the assertions about variance with $\sigma^2=v_\epsilon/m$.

Finally we give the triangular array argument, covering also the case with $\epsilon$ fixed and sufficiently small. Let $B=\lfloor n/m\rfloor\to\infty$. Center the $Z_j$ and replace each by the conditional version of radius $R=\lfloor B^{1/16}\rfloor$. The total error in $L^2$ is $o(\sqrt B)$ by (69.11). Use consecutive groups of $\lfloor B^{1/4}\rfloor$ blocks separated by gaps of $2R+1$ and discard the incomplete end. The discarded indices are $o(B)$, costing $o(\sqrt B)$ in $L^2$ by the subset variance bound and the truncation error. The retained sums are independent. Each has fourth moment $O(B)$ by the triangle inequality in $L^4$. Thus their fourth moments sum to $O(B^{7/4})=o(B^2)$, while their variances sum to $Bv_\epsilon+o(B)$, bounded below by a positive multiple of $B$. This proves convergence to a standard Gaussian after normalization. Indeed for the normalized variables the sum of absolute third moments tends to zero by Cauchy–Schwarz, so multiplying the second-order characteristic-function expansions gives $e^{-t^2/2}$. Convergence of distribution functions follows by smoothing with a small independent Gaussian, Fourier inversion and then letting its variance decrease to zero. The bounded errors in (69.12) are negligible at this scale. This proves (69.1) and (69.2).

**Numerical.** [check_limits.py](../scripts/check_limits.py) and [output](../data/check_limits.txt) check (69.9), positive and negative tilts in a model with memory, the interval enlargement cost and the rate-function optimization. The long-sample computations concern finite lengths. They do not validate an arbitrarily far probability tail.
