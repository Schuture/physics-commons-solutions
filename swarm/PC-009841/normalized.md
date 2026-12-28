# Why circuit-dependent normalization cannot repair containment

**Proved analytically.** This strengthens the orientation distinction of [spectrum.md](spectrum.md) to an obstruction against actual **normalized samplers**. Suppose $\alpha(3+\rho)<2$. For each $m$ consider any family of nonnegative scores $A_j(U,S)$ with $1\le j\le N_m$, $\log N_m=o(m)$. Only the following assumption on the scores is needed.

* For each $j$ there is a predetermined block of at least $\gamma m$ detector positions, where $\gamma>0$ is fixed. For each proposed exact mask $S$, its score is unchanged by arbitrary unitary mixing of the **clicked** rows in this block. The block can be different for different $j$.

Let $Z_j(U)=\sum_S A_j(U,S)$ be finite and positive almost everywhere, and $Q_{U,j}(S)=A_j(U,S)/Z_j(U)$. Then even a circuit-dependent mixture of the $Q_{U,j}$ has TV distance tending to one from the true law in Haar probability. This allows arbitrary computation of the normalizations. It also allows selecting a sample among subexponentially many such draws using $U$, since the small-probability bounds below are exponential.

For example, the scores may use **all** the unclicked rows and the subspace spanned by the clicked rows, arbitrary functions of the containment probabilities at every photon number, or full spectral information except for the basis within the indicated clicked block. They may depend arbitrarily on the proposed index set. In particular, rejection sampling from independently proposed masks using containment, even with unlimited trials, clipping or other changes of the scalar weights, cannot give a successful sampler in this region. This statement assumes the resulting scores have the row invariance above. Access to the containment evaluator on other sets can of course be used in ways that violate it.

## 1. A small block carries little information

For a predetermined block $D$ of sufficiently small fixed positive fraction $f$ of the modes, with $f\beta<1$, put $A=S\cap D$. The following implication is uniform in the positions of the block and the events:
\[
 \Pr_{\mathsf Q}(E(U,A))\le e^{-c m}
        \quad\Longrightarrow\quad \Pr_{\mathsf P}(E(U,A))\le e^{-c' m} \tag{1}
\]
for some $c'>0$ at fixed $c>0$. This follows from Section 2 of [fraction.md](fraction.md), using only its strict-side estimate, as follows. Keep the hidden photon total and split. For all ratios within a sufficiently small fixed neighborhood of their limits the posterior second moment is at most $\exp(c m/2)$ for large $m$. Otherwise choosing neighborhoods shrinking to zero would contradict the finite limit on every sequence of typical ratios. The probability of the complementary counts is exponentially small by the tail bounds there. Apply Cauchy–Schwarz on the retained counts. For this use (1) is an analytic implication of the strict-side calculation, which uses the integer sign certificates.

For an alternative verification of (1) requiring **no sign certificates**, one may take $f$ smaller. In the notation of Section 2 there, at $f=0$ the rate gap at any positive spin fraction $x$ is $I_\alpha^{\rm flat}(x)/2>0$. It stays positive on compact sets away from zero for all sufficiently small $f>0$ by lower semicontinuity, since the transform (1) there varies continuously with $f$ at each fixed tilt. Near zero the quadratic term stays strictly positive by smoothness (the flat transform has positive curvature). Thus the gap is nonnegative on the whole interval. The largest-term upper bound alone gives $\exp(o(m))$ for every sequence with the limiting ratios at this fixed $f$. This uses only the elementary spin bounds (2)–(5), (7)–(8), (12) of twocopy.md, taking the product of site transforms on the two groups. It suffices for the same Cauchy–Schwarz argument.

## 2. A statistic on the block

For a fixed proposed mask of typical size let $y$ be the top Takagi vector of $G_{SS}$ in [spectrum.md](spectrum.md). Require a fixed top gap smaller than its limiting gap so the direction is well defined up to phase. Let $h=|S|$ and
\[
       a=|A|,\qquad
       T_A=a\sum_{i\in A}|y_i|^4\bigg/\left(\sum_{i\in A}|y_i|^2\right)^2 .
\]
Define the event $E_D$ by the gap, $a\ge fp m/2$, nonzero denominator and
\[
          T_A\le 2-\epsilon_0,\qquad
                 0<\epsilon_0<(1-p)q^2 ,
\]
where $q>0$ is the constant in (3) of spectrum.md. With true probability tending to one $E_D$ holds, by the moments in Section 5 there applied to the coordinates in $A$. Indeed conditional on the index set the coordinates are exchangeable, the empirical first and second moments of $h|y_i|^2$ on a positive fraction of them converge to $1$ and $2(1-(1-p)q^2)$ by the same one- and two-site calculation.

For every fixed $S,U$, the probability of $E_D(VU,S)$ under a uniform rotation $V$ of the rows in $A$ is at most $e^{-c_0 m}$ for a fixed $c_0>0$ and all large $m$. The denominator and gap are invariant. When eligible, the normalized restriction of the vector to $A$ becomes uniform on that complex sphere. Thus $T_A$ is the ratio of the sample second moment of independent unit exponentials to the square of their sample mean. Its fixed lower deviations from two have exponentially small probability by the Chernoff upper bound for the mean and lower bound for the second moment (use negative tilt for the latter).

For many different predetermined blocks the preceding true-probability convergence needs a little care. In fact the true law satisfies
\[
                 \Pr_{\mathsf P}\left(\bigcap_{j\le N_m}E_{D_j}\right)\to1
                  \qquad(\log N_m=o(m))
 \tag{2}
\]
when blocks have common fraction $f$. To justify this with an exponential bound, use a **bounded** version of the statistic as follows. Replace $T_A$ in the definition of $E_D$ by
\[
       \frac1a\sum_{i\in A}
          \min\left\{\left(\frac{a|y_i|^2}{\sum_{r\in A}|y_r|^2}\right)^2,M\right\}
\]
for a sufficiently large fixed $M$. The uniform rotation bound still holds with some $c_0>0$, by choosing $M$ so the expectation of the truncated square of a unit exponential exceeds $2-\epsilon_0/4$ and using a small upper deviation allowance for the sample mean. For the true law one can couple the data to a uniform common permutation of all rows and the mask, by Haar invariance. Condition first on the global statistics. With probability tending to one, the gap and size are typical and the full empirical mean of $(h|y_i|^2)^2$ is at most $2-3\epsilon_0/2$. Also the mean of $\min(h|y_i|^2,M_1)$ is at least $1-\delta$ for a sufficiently large fixed $M_1$, since the empirical second moment is bounded and the untruncated mean is one. For each block, its click count concentrates with exponential accuracy about $fh$, and the clicked coordinates in it form a uniform subsample given the count. Bounded sample means without replacement have exponentially small probabilities of fixed deviations. For example reveal a random permutation one index at a time and use the bounded-difference martingale bound, coupling different next choices by a transposition. Apply this to the truncated first moment and to $\min((h|y_i|^2)^2,M)$. With exponentially high conditional probability the untruncated first moment in the block is at least $1-2\delta$ and the truncated second at most $2-5\epsilon_0/4$. After normalization by the block mean, the truncated statistic is at most $(2-5\epsilon_0/4)/(1-2\delta)^2<2-\epsilon_0$ for sufficiently small $\delta$. A union bound proves (2) for the bounded version, which we use below.

## 3. Rank of the normalization

Take the common $f$ in Section 1 smaller than $\gamma$, shrinking each predetermined block to this fraction. Use the rank
\[
          R_j(U,A)=\Pr_V\{Z_j(VU)\le Z_j(U)\},
\]
where $V$ rotates just the rows of $A=S\cap D_j$. Under $\mathsf Q$, conditional on $A$ the matrix is Haar. On a rotation orbit the upper cdf evaluated at a variable of its own law satisfies $\Pr(R_j<t)\le t$, including ties. Equivalently first apply one independent uniform rotation and then compute the rank. Hence by (1), with true probability tending to one **all** ranks are at least $t=e^{-c_0m/2}$, using the union bound. Crucially the rank only needs the observed bits in that small block, regardless of how the score itself depends on the other indices.

On a fixed orbit at fixed full $S$, when $R_j\ge t$ we have
\[
             Q_{U,j}(S)\le t^{-1}\mathbb E_V Q_{VU,j}(S).
\]
Indeed a fraction at least $t$ of the orbit has at most the current normalization, hence at least the current point probability, since the numerator is constant there. The right side is invariant on the orbit. Integrating under Haar, the bound of Section 2 gives
\[
  \mathbb E_U\sum_S Q_{U,j}(S)\,
        \mathbf1_{E_{D_j},\,R_j\ge t}
                           \le e^{-c_0m}/t .
\]
Intersect the events over $j$. The intersection has true probability tending to one by (1)–(2) and the rank argument, but exponentially small probability for any of the proposed mixtures by summing the last bound over $j$. This proves the normalized obstruction, including convergence of the conditional TV distance to one in Haar probability.


## 4. Sequential samplers that erase the clicked basis

**Proved analytically.** Fix a sufficiently small positive fraction $f_0$ as in the certificate-free version of Section 1 and give the sampler an arbitrary first stage on a predetermined block $D$ of this size. The first stage can use the entire circuit without restriction. Write $A$ for its reported clicks. Suppose that, given $(U,A)$, the conditional distribution of the remaining bits is an arbitrary mixture of $\exp(o(m))$ kernels
\[
                        Q_j(S\setminus A\mid U,A)
\]
that are each invariant under unitary mixing of the rows in $A$. The mixing weights may depend arbitrarily on $(U,A)$. Then the full TV error tends to one in Haar probability. This covers sequential rules whose next-bit probabilities use all the untouched rows, all the earlier unclicked rows, and the subspace of the earlier clicked rows, even when that subspace is updated with each click. It also allows $o(m)$ bits of extra state passed between the stages, provided the kernels given this state have the indicated invariance. Fresh randomness after the first stage is unrestricted.

Indeed, let $Q_{\rm first}(A\mid U)$ be the actual first-block law and $\overline P_D(A)$ the Haar-mean marginal there. Under the independent experiment the ratio $Q_{\rm first}/\overline P_D$ has expectation one. By Markov and (1), with true probability tending to one the ratio is at most $e^{c_0m/2}$, where $c_0$ is from the rotation bound in Section 2. Intersect this requirement with $E_D$. Its probability under the candidate joint law is at most
\[
 e^{c_0m/2}\sum_j \mathbb E_U \sum_{A,S'}
       \overline P_D(A)Q_j(S'\mid U,A)\mathbf1_{E_D(U,A\cup S')}
                \le e^{-c_0m/2+o(m)} .
\]
Insert a uniform rotation inside $A$ in the expectation to obtain the last inequality. This proves the claim. In particular the conditional mutual information under the true law between the remaining mask and the internal orientation of the clicked basis in the first block, given its mask and the rest of the circuit up to those rotations, is $\Omega(m)$. To see this take the product of the actual two conditional marginals, i.e. use the true first stage and the true tail averaged over the conditional law of the basis. This is a single invariant kernel. The displayed event bound and binary relative entropy give the lower bound, since the relative entropy to that product is exactly the stated conditional information.

The information statement by itself would give only a fixed lower bound on TV. The rare event gives the stronger separation even with the additional bits of state. The proof also applies to a choice among $\exp(o(m))$ such sequential laws with different predetermined first blocks, by (2) and a union bound for the first-stage likelihoods. A hidden variable of unrestricted size correlated with the entire circuit after seeing the first mask need not satisfy this hypothesis.

